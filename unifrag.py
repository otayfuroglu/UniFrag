import argparse
import re
import os
import itertools
from collections import Counter, deque
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from pymatgen.core import Molecule, Structure
from pymatgen.io.cif import CifParser


@dataclass
class FragmentResult:
    species: list
    coords: list
    # Indices of the atoms this code ADDED - the capping hydrogens and anything
    # the parity repair put on. The framework's own atoms are never moved or
    # deleted, so these are the only atoms a geometry complaint can be about;
    # carrying the list out to the extxyz lets the QA report say so instead of
    # judging every pair of atoms in the fragment.
    capped_h: list = None
    # Closed-shell formal charge (metal oxidation states + organic charges),
    # set by the MOF and COF paths; None means it could not be
    # judged. The fragment is written charge=0, so both writers quarantine
    # anything but 0. Macromolecule results keep the default and are not judged.
    formal_charge: object = 0
    # Net formal charge of the parent cell (MOF and COF; None = cannot judge).
    # Nonzero means this fragment was neutralised by caps, not by the parent's
    # own protons; the writer records it as parent_charge=.
    parent_charge: object = 0


_EXTXYZ_Z = {
    "H": 1, "He": 2, "Li": 3, "Be": 4, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9,
    "Ne": 10, "Na": 11, "Mg": 12, "Al": 13, "Si": 14, "P": 15, "S": 16, "Cl": 17,
    "Ar": 18, "K": 19, "Ca": 20, "Ti": 22, "V": 23, "Cr": 24, "Mn": 25, "Fe": 26,
    "Co": 27, "Ni": 28, "Cu": 29, "Zn": 30, "Ga": 31, "Ge": 32, "As": 33,
    "Se": 34, "Br": 35, "Zr": 40, "Mo": 42, "Ru": 44, "Rh": 45, "Pd": 46,
    "Ag": 47, "Cd": 48, "In": 49, "Sn": 50, "Sb": 51, "Te": 52, "I": 53,
    "W": 74, "Pt": 78, "Au": 79, "Hg": 80, "Pb": 82, "Bi": 83,
}


# Atomic numbers for the parity repair and the open-shell quarantine. One
# table, so the repair and the quarantine can never disagree about what is odd.
_PARITY_Z = {
    "H": 1, "He": 2, "Li": 3, "Be": 4, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9,
    "Ne": 10, "Na": 11, "Mg": 12, "Al": 13, "Si": 14, "P": 15, "S": 16, "Cl": 17,
    "Ar": 18, "K": 19, "Ca": 20, "Sc": 21, "Ti": 22, "V": 23, "Cr": 24, "Mn": 25,
    "Fe": 26, "Co": 27, "Ni": 28, "Cu": 29, "Zn": 30, "Ga": 31, "Ge": 32, "As": 33,
    "Se": 34, "Br": 35, "Kr": 36, "Zr": 40, "Nb": 41, "Mo": 42, "Tc": 43, "Ru": 44,
    "Rh": 45, "Pd": 46, "Ag": 47, "Cd": 48, "In": 49, "Sn": 50, "Sb": 51, "Te": 52,
    "I": 53, "Xe": 54, "La": 57, "Ce": 58, "Pr": 59, "Nd": 60, "Pm": 61, "Sm": 62,
    "Eu": 63, "Gd": 64, "Tb": 65, "Dy": 66, "Ho": 67, "Er": 68, "Tm": 69, "Yb": 70,
    "Lu": 71, "Hf": 72, "Ta": 73, "W": 74, "Re": 75, "Os": 76, "Ir": 77, "Pt": 78,
    "Au": 79, "Hg": 80, "Tl": 81, "Pb": 82, "Bi": 83
}


def _electron_count(species):
    """Total electron count of a neutral fragment. Odd means an open shell."""
    return sum(_EXTXYZ_Z.get(s, 6) for s in species)


def _ligand_electron_count(species):
    """Electron count of the non-metal atoms: the parity a COF must keep even.

    In an M(II) macrocycle (porphyrin2-, Pc2-, salen2-) the metal's two donated
    electrons leave ligand parity unchanged, so a closed-shell ligand has an
    even count here. An odd total that remains belongs to the metal (Cu(II)
    d9, Co(II) d7) and is a spin state for the QM setup, not a defect.
    """
    return sum(_EXTXYZ_Z.get(s, 6) for s in species if s not in COFFragmenter.METALS)


def _cof_frame_verdict(species, formal_charge, parent_charge):
    """(quarantine reason or None, parent tag) of one COF frame.

    A frame is written charge=0, so it must be closed-shell (even ligand
    electron count, checked first) and formally neutral; a formal charge of
    None (no plausible closed-shell reading) is held too. parent_charge= is
    put on every frame of a parent whose own net formal charge is not 0
    ("unknown" when it cannot be judged), whether or not the frame is held.
    """
    ptag = "" if parent_charge == 0 else (
        f"parent_charge={'unknown' if parent_charge is None else parent_charge}")
    z = _ligand_electron_count(species)
    if z % 2:
        reason = f"quarantine=odd_electron zsum={z}"
    elif formal_charge != 0:
        reason = ("quarantine=charge formal_charge="
                  f"{'unknown' if formal_charge is None else formal_charge}")
    else:
        return None, ptag
    return f"{reason} {ptag}".strip(), ptag


def _is_quaternary_ammonium(idx, species, coords):
    """Is atom `idx` a quaternary ammonium nitrogen, N+(C)4?

    A nitrogen with exactly four neighbours within bonding range, all of them
    carbon, all at single-bond length (1.40-1.60 A). Four bonds is its real
    valence, so valence checks must not count it as over-coordinated. Same
    criterion as the exemption in COFFragmenter.prescan_parent, which applies
    it to the periodic parent's perceived bonds.

    Fragments are always emitted neutral (charge 0), so a fragment holding one
    of these is closed-shell only after the parity repair adds a hydrogen
    (1062, 671, 673, 674: cationic frameworks deposited without counter-ions).

    Excluded on purpose: a nitrogen with any H or non-carbon neighbour, or
    with a neighbour outside 1.40-1.60 A. 1210's "four-coordinate" nitrogen
    carries two hydrogens superimposed at 0.989 A and is an artifact.
    """
    if species[idx] != "N":
        return False
    co = np.asarray(coords, dtype=float)
    d = np.linalg.norm(co - co[idx], axis=1)
    near = [j for j in range(len(species)) if j != idx and d[j] < 1.75]
    return len(near) == 4 and all(
        species[j] == "C" and 1.40 < d[j] < 1.60 for j in near
    )


# ---------------------------------------------------------------------------
# Closed-shell formal charge
#
# A fragment is written with charge=0, so its organic part must carry exactly
# the charge that cancels the metals. These helpers find the formal charge of
# each non-metal molecule from its bond graph alone: every heavy atom has a
# neutral valence v, and its v - degree free valences must be paired into pi
# bonds with bonded neighbours. An unpaired free valence is a lone pair, a -1
# charge; N and P may take one extra bond as +1 (ammonium, pyridinium). The
# pairing is a maximum-weight matching, solved per pi system, whose weights
# make the structure minimise implausible charges (any charge on C/B/Si, or +
# on O/halogen), then charged atoms, then prefer more pi bonds. RDKit's
# DetermineBondOrders gives the same answer on clean molecules but needs hours
# on a 900-atom frame and turns pyridinium into carbanions.
# ---------------------------------------------------------------------------
_FC_BAD = 1000000      # weight of one implausible charge
_FC_CHG = 1000         # weight of one other charged atom
_FC_BOND = 1           # bonus per pi bond
# element -> (neutral valences, may take an onium bond, unpaired-valence class)
_FC_VALENCE = {
    "C": ((4,), False, "bad"), "Si": ((4,), False, "bad"), "B": ((3,), False, "bad"),
    "N": ((3,), True, "chg"), "O": ((2,), False, "chg"),
    "S": ((2, 4, 6), False, "chg"), "Se": ((2, 4, 6), False, "chg"),
    "P": ((3, 5), True, "chg"),
    "F": ((1,), False, "chg"), "Cl": ((1, 3, 5, 7), False, "chg"),
    "Br": ((1, 3, 5, 7), False, "chg"), "I": ((1, 3, 5, 7), False, "chg"),
}


def _fc_states(species, adj, i):
    """Valence states of atom i as [(free valences, fixed charge, onium)],
    or None for an element with no closed-shell reading here."""
    s = species[i]
    if s not in _FC_VALENCE:
        return None
    d = len(adj[i])
    vals, onium, _ = _FC_VALENCE[s]
    if len(vals) > 1 and not any(
            species[j] in ("O", "N") and len(adj[j]) == 1 for j in adj[i]):
        # Expanded valence only toward a terminal O/N (S=O, P=O, Cl=O); a
        # thioether or thiophene S is divalent.
        vals = vals[:1]
    # Onium (one bond more, +1) only from the normal valence: phosphonium,
    # never a six-bonded P+.
    out = [(v - d, 0, onium and v == vals[0]) for v in vals if d <= v]
    if not out and d == vals[-1] + 1:
        if s in ("N", "P", "S", "Se", "O"):
            out = [(0, +1, False)]          # ammonium, sulfonium, oxonium
        elif s == "B":
            out = [(0, -1, False)]          # borate
    return out or None


def _fc_atom_flags(sym, q):
    """(implausible, charged) for an atom of element sym with charge q."""
    if not q:
        return 0, 0
    if sym in ("C", "Si", "B") and not (sym == "B" and q == -1):
        return 1, 0
    if q > 0 and sym in ("O", "F", "Cl", "Br", "I"):
        return 1, 0
    return 0, 1


def _fc_solve(species, atoms, adj, pick, forbid=frozenset()):
    """Best pairing of one pi system for fixed valence states.
    Returns (charge, implausible, charged, {atom: charge})."""
    charge, _pairs = _fc_match(species, atoms, adj, pick, forbid)
    bad = chg = 0
    for i, q in charge.items():
        b, c = _fc_atom_flags(species[i], q)
        bad += b
        chg += c
    return sum(charge.values()), bad, chg, charge


def _fc_match(species, atoms, adj, pick, forbid=frozenset()):
    """The matching behind _fc_solve: ({atom: charge}, {frozenset(i, j): n
    pi bonds}). `forbid` holds atom pairs that may not share a pi bond, so a
    caller can ask whether a pi bond is forced."""
    import networkx as nx
    inside = set(atoms)
    slots, gain, base = {}, {}, {}
    for i in atoms:
        m, fq, onium = pick[i]
        unf = _FC_BAD if _FC_VALENCE[species[i]][2] == "bad" else _FC_CHG
        base[i] = fq - m
        slots[i] = [(i, k) for k in range(m)]
        for s in slots[i]:
            gain[s] = unf
        if onium:
            s = (i, m)
            slots[i].append(s)
            gain[s] = -_FC_CHG
    g = nx.Graph()
    for i in atoms:
        for j in adj[i]:
            if j <= i or j not in inside:
                continue
            if forbid and frozenset((i, j)) in forbid:
                continue
            for a in slots[i]:
                for b in slots[j]:
                    w = gain[a] + gain[b] + _FC_BOND
                    if w > 0:
                        g.add_edge(a, b, weight=w)
    charge = dict(base)
    pairs = {}
    if g.number_of_edges():
        for a, b in nx.max_weight_matching(g):
            charge[a[0]] += 1
            charge[b[0]] += 1
            k = frozenset((a[0], b[0]))
            pairs[k] = pairs.get(k, 0) + 1
    return charge, pairs


# Longest C=X still read as a double bond when its ring is also quinoid, and
# the shortest longest-ring-bond of a quinoid ring. Measured on 3109 CR MOFs:
# quinones (dhbq, anilate) draw C=O at 1.20-1.28 A in rings whose longest C-C is
# 1.47-1.55 A; phenolates have an even ring (<= 1.46 A) or C-O >= 1.29 A.
# Below _CARBONYL_MAX_CX the bond is double whatever the ring looks like: an
# idealised model may draw a quinone ring even (WUTBEU, C=O 1.20 A), while the
# shortest phenolate C-O on an even ring was 1.256 A.
_CARBONYL_MAX_CX = {"O": 1.23, "S": 1.65}
_QUINOID_MAX_CX = {"O": 1.285, "S": 1.71}
_QUINOID_MIN_RING_MAX_CC = 1.465


def _fc_aryl_oxide_bonds(species, adj, dist):
    """C-X bonds (X = terminal O or S) that are single because the ring
    carbon belongs to a benzene ring: frozenset of frozenset((c, x)), the
    `forbid` argument of _fc_molecule.

    The bond graph alone cannot tell dobdc(4-) from its two-electron oxidised
    quinone (2-): both have the same atoms, and fewer charged atoms wins. The
    geometry can. C=X needs a carbonyl-length C-X, or a short C-X AND a
    six-membered all-carbon sp2 ring with a long C-C bond; anything else is a
    phenolate or thiolate. Not
    covered: N (diimine/diamide), Se, rings of another size or with a
    heteroatom (pyridone), and semiquinones, which are not closed-shell.
    `dist(i, j)` returns the bonded distance.
    """
    out = set()
    for x in adj:
        if species[x] not in _QUINOID_MAX_CX:
            continue
        heavy = [j for j in adj[x] if species[j] != "H"]
        if len(heavy) != 1 or species[heavy[0]] != "C":
            continue
        c = heavy[0]
        if dist(c, x) <= _CARBONYL_MAX_CX[species[x]]:
            continue
        rings = _fc_sp2_c6_rings(species, adj, c)
        if not rings:
            continue
        quinoid = dist(c, x) <= _QUINOID_MAX_CX[species[x]] and all(
            max(dist(r[k], r[(k + 1) % 6]) for k in range(6)) >= _QUINOID_MIN_RING_MAX_CC
            for r in rings)
        if not quinoid:
            out.add(frozenset((c, x)))
    return frozenset(out)


def _fc_sp2_c6_rings(species, adj, c):
    """Six-membered rings of three-connected carbons through atom c."""
    def sp2(k):
        return species[k] == "C" and len(adj[k]) == 3
    if not sp2(c):
        return []
    rings, stack = [], [[c]]
    while stack:
        path = stack.pop()
        for j in adj[path[-1]]:
            if len(path) == 6:
                if j == c and path[1] < path[-1]:
                    rings.append(path)
            elif j not in path and sp2(j):
                stack.append(path + [j])
    return rings


def _fc_molecule(species, comp, adj, cache=None, forbid=frozenset()):
    """(charge, implausible, charged, {atom: charge}) of the best closed-shell
    structure of one molecule, or None when it has none (a bare or bridging
    H, an element outside the table, too many S/P states to enumerate).
    `forbid`: bonds that may not be double (_fc_aryl_oxide_bonds); it must be
    the same for every call that shares a `cache`."""
    import itertools
    for i in comp:
        if species[i] == "H" and len(adj[i]) != 1:
            return None
    heavy = [i for i in comp if species[i] != "H"]
    if not heavy:
        return None
    states = {}
    for i in heavy:
        st = _fc_states(species, adj, i)
        if st is None:
            return None
        states[i] = st
    pi_atoms = {i for i in heavy if any(m > 0 or on for m, _, on in states[i])}
    q = bad = chg = 0
    charges = {}
    for i in heavy:
        if i not in pi_atoms:
            fq = states[i][0][1]
            charges[i] = fq
            b, c = _fc_atom_flags(species[i], fq)
            q, bad, chg = q + fq, bad + b, chg + c
    heavy_adj = {i: [j for j in adj[i] if j in pi_atoms] for i in pi_atoms}
    for system in _fc_components(heavy_adj):
        key = None
        if cache is not None:
            ring = set(system).union(*(adj[i] for i in system))
            key = frozenset((i, len(adj[i])) for i in ring if species[i] != "H")
            if key in cache:
                res = cache[key]
                if res is None:
                    return None
                sq, sb, sc, sch = res
                q, bad, chg = q + sq, bad + sb, chg + sc
                charges.update(sch)
                continue
        multi = [i for i in system if len(states[i]) > 1]
        best = best_key = None
        if len(multi) <= 8:
            for choice in itertools.product(*[range(len(states[i])) for i in multi]):
                pick = {i: states[i][0] for i in system}
                for i, k in zip(multi, choice):
                    pick[i] = states[i][k]
                # The matching's pi-bond bonus cannot tell a nitro O=N+-O-
                # (net 0) from a triazolate read as C=N+=C (net +1 instead of
                # -1): both take one onium bond for one more pi bond. Solve
                # with and without onium bonds and let |charge| decide; on a
                # tie the anion wins.
                variants = [pick]
                if any(on for _, _, on in pick.values()):
                    variants.append({i: (m, fq, False) for i, (m, fq, _) in pick.items()})
                for onium_off, v in enumerate(variants):
                    res = _fc_solve(species, system, adj, v, forbid)
                    key = (res[1], res[2], abs(res[0]), 1 - onium_off if len(variants) > 1 else 0)
                    if best_key is None or key < best_key:
                        best, best_key = res, key
        if cache is not None:
            cache[key] = best
        if best is None:
            return None
        q, bad, chg = q + best[0], bad + best[1], chg + best[2]
        charges.update(best[3])
    return q, bad, chg, charges


def _fc_components(adj):
    seen, comps = set(), []
    for i in sorted(adj):
        if i in seen:
            continue
        stack, comp = [i], []
        seen.add(i)
        while stack:
            c = stack.pop()
            comp.append(c)
            for nb in adj[c]:
                if nb not in seen:
                    seen.add(nb)
                    stack.append(nb)
        comps.append(sorted(comp))
    return comps


def _write_extxyz(filepath, species, coords, label, extra="", capped_h=None,
                  charge=0):
    """
    Writes a molecular fragment to an ExtXYZ file.
    Does not require any external library (like ASE) to ensure zero-dependency robustness.

    `capped_h` records which atoms this code added. It goes in the comment line
    as a key=value pair, which is valid extxyz and ignored by any reader that
    does not ask for it, so the per-atom columns stay exactly as they were.

    `charge` is the net charge a QM code should use. It is written on every
    frame, including 0, so a consumer never has to guess. Every fragment is
    neutral today; the field is there
    so charged fragments can be added later without changing the format.
    """
    # charge goes before capped_h: ASE's comment-line parser reads an empty
    # capped_h="" as swallowing the key after it.
    suffix = f" charge={int(charge)}"
    suffix += f" {extra}" if extra else ""
    # An empty list still gets written: "this fragment has no added atoms" and
    # "nobody recorded which atoms were added" are different facts, and the QA
    # report has to tell them apart before it decides what a contact means.
    if capped_h is not None:
        suffix += ' capped_h="' + " ".join(str(int(i)) for i in sorted(set(capped_h))) + '"'
    with open(filepath, "a") as f:
        f.write(f"{len(species)}\n")
        f.write(f"Properties=species:S:1:pos:R:3 label={label}{suffix} pbc=\"F F F\"\n")
        for sym, pos in zip(species, coords):
            f.write(f"{sym:<8}{pos[0]:16.8f}{pos[1]:16.8f}{pos[2]:16.8f}\n")


def _parse_extxyz(filepath):
    """
    Parses a multi-frame ExtXYZ file and returns a list of dictionaries:
    [{'label': label, 'species': [...], 'coords': [...]}, ...]
    """
    import os
    if not os.path.exists(filepath):
        return []
    frames = []
    with open(filepath, "r") as f:
        lines = f.readlines()
    
    i = 0
    n_lines = len(lines)
    while i < n_lines:
        line = lines[i].strip()
        if not line:
            i += 1
            continue
        try:
            n_atoms = int(line)
        except ValueError:
            i += 1
            continue
        
        if i + 1 >= n_lines:
            break
        comment = lines[i + 1].strip()
        
        label = ""
        if "label=" in comment:
            parts = comment.split("label=")
            if len(parts) > 1:
                val = parts[1].split()[0]
                if val.startswith('"') and val.endswith('"'):
                    val = val[1:-1]
                elif val.startswith("'") and val.endswith("'"):
                    val = val[1:-1]
                label = val
        
        species = []
        coords = []
        for j in range(n_atoms):
            idx = i + 2 + j
            if idx >= n_lines:
                break
            atom_line = lines[idx].strip()
            if not atom_line:
                continue
            parts = atom_line.split()
            if len(parts) >= 4:
                species.append(parts[0])
                coords.append([float(parts[1]), float(parts[2]), float(parts[3])])
        
        capped_h = None
        if 'capped_h="' in comment:
            val = comment.split('capped_h="', 1)[1].split('"', 1)[0]
            capped_h = [int(t) for t in val.split() if t.lstrip("-").isdigit()]

        # Absent (files written before the tag existed) means neutral.
        charge = 0
        for tok in comment.split():
            if tok.startswith("charge="):
                try:
                    charge = int(tok.split("=", 1)[1])
                except ValueError:
                    pass

        if len(species) == n_atoms:
            frames.append({
                "label": label,
                "species": species,
                "coords": coords,
                "capped_h": capped_h,
                "charge": charge,
            })
        i += 2 + n_atoms
    return frames


def _natural_sort_key(path):
    """Sort key that orders 9.cif < 106.cif < 1006.cif (numbers by value).

    Input order decides which of two duplicate structures keeps the shared
    fragment, so it is part of the output: with this, the lowest-numbered
    structure wins, independent of how the files are listed on disk.
    """
    name = os.path.basename(path)
    # The name itself breaks ties ("01.cif" vs "1.cif", "A1" vs "a1"), which
    # would otherwise fall back to whatever order glob happened to return.
    return ([int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", name)],
            name)


# Two same-element atoms closer than this are one atom generated twice by
# CIF symmetry expansion: an atom lying a few hundredths of an A off a
# symmetry element is not merged by pymatgen's own (fractional) site
# tolerance. IRMOF-10 in Fm-3m, whose fragments are clean, has such pairs at
# 0.016 A (96 C, 96 H) and 0.052 A (96 H). Over all 5226 CR MOFs and 884
# HCNO COFs the closest pairs of any kind are 1210's H-H at 0.051 A - the
# same signature - and then 0.149 (1116), 0.176 (657), 0.18 (WILDUR Cl-Cl),
# 0.37 ...: real disorder or defects, which stay rejected. The cut sits in
# that gap.
_SYMMETRY_DUPLICATE_TOL = 0.10


def _tol_less(a, b, tol):
    """Lexicographic `a < b` where entries within `tol` count as equal, so
    float noise never decides between geometrically equivalent choices."""
    for x, y in zip(a, b):
        if x < y - tol:
            return True
        if x > y + tol:
            return False
    return False


def _merge_symmetry_duplicates(struct, tol=_SYMMETRY_DUPLICATE_TOL):
    """Copy of `struct` with same-element sites closer than `tol` merged
    (the higher index removed). Used only for judging a parent in the
    pre-scan; the parent file and the fragmenter are untouched."""
    i, j, _img, _d = struct.get_neighbor_list(tol)
    drop = sorted({int(max(a, b)) for a, b in zip(i, j)
                   if a != b and struct[int(a)].species == struct[int(b)].species})
    if not drop:
        return struct
    merged = struct.copy()
    merged.remove_sites(drop)
    return merged


def _collection_key(species, coords):
    """Cross-structure duplicate key of the MOF and COF collections (H-aware).

    See COFFragmenter._chemical_identity_key(include_h=True): heavy-atom
    formula + H count + a Weisfeiler-Lehman hash of the heavy-atom bond graph
    (metal-N/O bonds up to 2.6 A) with each heavy atom labelled by its H
    count. Two frames match only if they are the same molecule with the H in
    the same places; conformers and lattice noise still collapse. Kept as one
    module function so the flush, the quarantine release and the resume
    loader can never disagree about what counts as the same fragment.

    The MOF collection used the heavy-atom formula alone at first, which
    dropped different molecules as "duplicates": terephthalic acid (C8H6O4)
    after cyclohexane-1,4-dicarboxylic acid (C8H12O4), MAQBEO's linker
    (C18H18O8) after KEFBEE's (C18H10O8) - 573 of 1421 dropped frames on the
    1110-Zn set. The heavy-formula key is still used WITHIN one structure.
    """
    return COFFragmenter._chemical_identity_key(species, coords, include_h=True)


def _clean_base_of(path):
    """The stem every fragment label of this input file starts with: file name
    without .cif/.sdf/.pdb, with [ ] _ removed (the same rule the flush functions
    use to build labels)."""
    base = _strip_input_ext(os.path.basename(path))
    return base.replace("[", "").replace("]", "").replace("_", "")


def _strip_input_ext(name):
    """File name without its .cif/.sdf/.pdb extension."""
    return name[:-4] if name.lower().endswith((".cif", ".sdf", ".pdb")) else name


def _list_structure_files(folder):
    """The .cif and .sdf inputs of a folder, in natural order. Labels are built
    from the stem alone, so when X.cif and X.sdf are both present only the CIF
    (it has the unit cell) is used."""
    import glob
    cifs = glob.glob(os.path.join(folder, "*.cif"))
    stems = {_clean_base_of(c) for c in cifs}
    sdfs = []
    for f in glob.glob(os.path.join(folder, "*.[sS][dD][fF]")):
        if _clean_base_of(f) in stems:
            print(f"Skipping {os.path.basename(f)}: a CIF with the same name is present.")
        else:
            sdfs.append(f)
    return sorted(cifs + sdfs, key=_natural_sort_key)


# Box for a structure without a unit cell. Both supercell builders repeat any
# axis shorter than 30 A, so a longer one keeps a single copy, and the empty
# margin is far beyond every bond and stacking distance.
_SDF_MIN_BOX = 31.0
_SDF_VACUUM = 20.0


def _sdf_to_cif(sdf_path, out_dir):
    """Write the first molecule of an SDF file as a P1 CIF in out_dir, centred
    in a box with empty space around it, and return the CIF's path.

    SDF has no unit cell, so the structure is treated as a finite model: cuts
    are made inside it, and nothing continues across the box. Only elements and
    3D coordinates are used; bonds are found from distances, as for a CIF."""
    from rdkit import Chem
    from pymatgen.core import Lattice
    from pymatgen.io.cif import CifWriter
    name = os.path.basename(sdf_path)
    # No sanitization: metal centres break RDKit's valence rules.
    supplier = Chem.SDMolSupplier(str(sdf_path), sanitize=False, removeHs=False)
    mol = supplier[0] if len(supplier) else None
    if mol is None or mol.GetNumAtoms() == 0:
        raise ValueError(f"{name} holds no readable molecule")
    if len(supplier) > 1:
        print(f"Warning: {name} holds {len(supplier)} molecules; only the first is used.")
    if mol.GetNumConformers() == 0 or not mol.GetConformer().Is3D():
        raise ValueError(f"{name} has no 3D coordinates (2D drawing)")
    species = [a.GetSymbol() for a in mol.GetAtoms()]
    if any(a.GetAtomicNum() == 0 for a in mol.GetAtoms()):
        raise ValueError(f"{name} contains placeholder atoms (R groups or '*')")
    if "C" in species and "H" not in species:
        raise ValueError(f"{name} has no hydrogens; add them before fragmenting "
                         "(SDF files often leave them out)")
    xyz = np.array(mol.GetConformer().GetPositions(), dtype=float)
    lo, hi = xyz.min(axis=0), xyz.max(axis=0)
    box = np.maximum(hi - lo + _SDF_VACUUM, _SDF_MIN_BOX)
    struct = Structure(Lattice.orthorhombic(*box), species,
                       xyz - (lo + hi) / 2 + box / 2, coords_are_cartesian=True)
    cif_path = os.path.join(out_dir, _strip_input_ext(name) + ".cif")
    CifWriter(struct).write_file(cif_path)
    print(f"Read {name}: {len(species)} atoms, no unit cell; treated as a finite structure.")
    return cif_path


def _label_belongs_to(label, clean_base):
    """Was this collection frame written for the input file `clean_base`?

    A bare prefix test is not enough: "1" is a prefix of "10FragCof" and
    "1006FragCof", so re-running 1.cif in single-file mode used to delete the
    fragments of 10, 100, 1006, ... as well. A label is the stem followed
    directly by "Frag" (COF/MOF) or by "W" and a digit (bio windows).
    """
    if not label.startswith(clean_base):
        return False
    rest = label[len(clean_base):]
    return rest.startswith("Frag") or (rest[:1] == "W" and rest[1:2].isdigit())


def _load_seen_keys_from_extxyz(filepath, key_fn=None, exclude_base=None):
    """Duplicate keys of every frame already in a collection.

    `exclude_base` skips the frames of the file being (re)processed. Without
    it, a single-file re-run finds its own previous fragments, discards every
    new one as a duplicate of itself, and `_update_extxyz_collection` then
    deletes the old ones too - the file vanishes from the collection.
    """
    seen_keys = set()
    if key_fn is None:
        key_fn = _collection_key
    frames = _parse_extxyz(filepath)
    for frame in frames:
        if exclude_base is not None and _label_belongs_to(frame["label"], exclude_base):
            continue
        seen_keys.add(key_fn(frame["species"], frame["coords"]))
    return seen_keys


def _update_csv_rows(csv_path, file_basename, new_rows_data, header):
    import os
    existing_lines = []
    if os.path.exists(csv_path):
        with open(csv_path, "r") as f:
            existing_lines = f.readlines()
            
    filtered_lines = []
    header_found = False
    for idx, line in enumerate(existing_lines):
        if idx == 0 and ("cif_file" in line or "pdb_file" in line):
            filtered_lines.append(line)
            header_found = True
            continue
        parts = line.split(",")
        if parts and parts[0] == file_basename:
            continue
        filtered_lines.append(line)
        
    if not header_found and header:
        filtered_lines.insert(0, header if header.endswith("\n") else header + "\n")
        
    temp_path = csv_path + ".tmp"
    try:
        with open(temp_path, "w") as f:
            f.writelines(filtered_lines)
            f.writelines(new_rows_data)
        if os.path.exists(csv_path):
            os.remove(csv_path)
        os.rename(temp_path, csv_path)
    except Exception as e:
        if os.path.exists(temp_path):
            os.remove(temp_path)
        raise e


def _update_extxyz_collection(extxyz_path, clean_base, new_fragments):
    import os
    existing_frames = []
    if os.path.exists(extxyz_path):
        existing_frames = _parse_extxyz(extxyz_path)
    
    remaining_frames = [f for f in existing_frames
                        if not _label_belongs_to(f["label"], clean_base)]
    
    temp_path = extxyz_path + ".tmp"
    try:
        if os.path.exists(temp_path):
            os.remove(temp_path)
            
        for f in remaining_frames:
            # Keep whatever provenance the frame already carried: rewriting the
            # whole file to replace one structure must not strip the capped_h
            # list off every other frame in it.
            _write_extxyz(temp_path, f["species"], f["coords"], f["label"],
                          capped_h=f.get("capped_h"), charge=f.get("charge", 0))

        for frag in new_fragments:
            species, coords, label = frag[0], frag[1], frag[2]
            capped_h = frag[3] if len(frag) > 3 else None
            charge = frag[4] if len(frag) > 4 else 0
            _write_extxyz(temp_path, species, coords, label, capped_h=capped_h,
                          charge=charge)
            
        if os.path.exists(temp_path):
            if os.path.exists(extxyz_path):
                os.remove(extxyz_path)
            os.rename(temp_path, extxyz_path)
    except Exception as e:
        if os.path.exists(temp_path):
            os.remove(temp_path)
        raise e


class BaseFragmenter:
    METALS = set()
    def __init__(self, radius=6.0):
        self.radius = float(radius)

    @staticmethod
    def cap_bond_length(site_species):
        if site_species == "C":
            return 1.09
        if site_species == "N":
            return 1.01
        if site_species == "Si":
            return 1.48
        if site_species == "B":
            return 1.19
        # P-H and S-H are much longer than O-H; both used to fall through to
        # the 0.96 A O-H length.
        if site_species == "P":
            return 1.42
        if site_species == "S":
            return 1.34
        return 0.96

    @staticmethod
    def _orthonormal_basis(u):
        trial = np.array([1.0, 0.0, 0.0])
        if abs(np.dot(u, trial)) > 0.9:
            trial = np.array([0.0, 1.0, 0.0])
        e1 = np.cross(u, trial)
        n1 = np.linalg.norm(e1)
        if n1 < 1e-12:
            e1 = np.array([0.0, 0.0, 1.0])
            n1 = np.linalg.norm(e1)
        e1 = e1 / n1
        e2 = np.cross(u, e1)
        e2 = e2 / np.linalg.norm(e2)
        return e1, e2

    @staticmethod
    def _score_candidate_h(candidate_pos, species, coords, parent_idx):
        min_h = float("inf")
        min_heavy = float("inf")
        for i, s in enumerate(species):
            d = np.linalg.norm(candidate_pos - np.array(coords[i]))
            if s == "H":
                if d < min_h:
                    min_h = d
            else:
                if i != parent_idx and d < min_heavy:
                    min_heavy = d
        return min_h, min_heavy

    def place_capping_h(self, parent_idx, base_vec, bl, species, coords, min_hh=1.5, min_heavy=0.9, min_o_contact=1.1, capped_h_flags=None):
        parent_pos = np.array(coords[parent_idx])
        vnorm = np.linalg.norm(base_vec)
        if vnorm < 1e-12:
            return
        u = base_vec / vnorm
        e1, e2 = self._orthonormal_basis(u)

        theta_list = [0.0, 20.0, 35.0, 50.0, 65.0, 80.0, 110.0, 140.0, 170.0]
        phi_list = [0.0, 60.0, 120.0, 180.0, 240.0, 300.0]
        directions = []
        for th in theta_list:
            th_r = np.deg2rad(th)
            ct, st = np.cos(th_r), np.sin(th_r)
            if th == 0.0:
                directions.append(u)
            else:
                for ph in phi_list:
                    ph_r = np.deg2rad(ph)
                    dir_vec = ct * u + st * (np.cos(ph_r) * e1 + np.sin(ph_r) * e2)
                    directions.append(dir_vec / np.linalg.norm(dir_vec))

        parent_species = species[parent_idx]
        for dvec in directions:
            cand = parent_pos + dvec * bl
            too_close_to_o = False
            for oi, os in enumerate(species):
                if os != "O":
                    continue
                if parent_species == "O" and oi == parent_idx:
                    continue
                if np.linalg.norm(cand - np.array(coords[oi])) < min_o_contact:
                    too_close_to_o = True
                    break
            if too_close_to_o:
                continue
            mh, mheavy = self._score_candidate_h(cand, species, coords, parent_idx)
            if mh >= min_hh and mheavy >= min_heavy:
                species.append("H")
                coords.append(cand)
                if capped_h_flags is not None:
                    capped_h_flags.append(True)
                return

    @staticmethod
    def _get_mic_vector(supercell, site_a_coords, site_b_coords):
        frac_delta = supercell.lattice.get_fractional_coords(site_b_coords) - supercell.lattice.get_fractional_coords(site_a_coords)
        frac_delta = frac_delta - np.round(frac_delta)
        return supercell.lattice.get_cartesian_coords(frac_delta)

    @staticmethod
    def oxygen_already_protonated(parent_idx, species, coords, oh_cutoff=1.5):
        if species[parent_idx] != "O":
            return False
        opos = np.array(coords[parent_idx])
        for i, s in enumerate(species):
            if s != "H":
                continue
            if np.linalg.norm(opos - np.array(coords[i])) <= oh_cutoff:
                return True
        return False

    def _oxygen_protonated(self, idx, species, coords):
        """Hook: is this oxygen already carrying a hydrogen?

        The base answer is the historical 1.5 A radius test, which also sees a
        hydrogen belonging to a neighbouring oxygen. COFFragmenter overrides
        it; see that docstring.
        """
        return self.oxygen_already_protonated(idx, species, coords)

    def refine_h_geometry_with_rdkit(self, species, coords, capped_h_indices=None, max_iters=300):
        if not species or "H" not in species:
            return
        try:
            from rdkit import Chem
            from rdkit.Chem import AllChem
            from rdkit.Geometry import Point3D
        except Exception:
            return

        try:
            rw = Chem.RWMol()
            for sp in species:
                rw.AddAtom(Chem.Atom(sp))

            n = len(species)
            for i in range(n):
                ci = np.array(coords[i], dtype=float)
                for j in range(i + 1, n):
                    d = np.linalg.norm(ci - np.array(coords[j], dtype=float))
                    if self.is_valid_bond(species[i], species[j], d):
                        rw.AddBond(i, j, Chem.BondType.SINGLE)

            mol = rw.GetMol()
            mol.UpdatePropertyCache(strict=False)
            try:
                Chem.SanitizeMol(
                    mol,
                    sanitizeOps=(
                        Chem.SanitizeFlags.SANITIZE_FINDRADICALS
                        | Chem.SanitizeFlags.SANITIZE_SETAROMATICITY
                        | Chem.SanitizeFlags.SANITIZE_SETCONJUGATION
                        | Chem.SanitizeFlags.SANITIZE_SETHYBRIDIZATION
                        | Chem.SanitizeFlags.SANITIZE_SYMMRINGS
                    ),
                )
            except Exception:
                pass

            conf = Chem.Conformer(n)
            for i, c in enumerate(coords):
                x, y, z = [float(v) for v in c]
                conf.SetAtomPosition(i, Point3D(x, y, z))
            mol.AddConformer(conf, assignId=True)

            if not AllChem.UFFHasAllMoleculeParams(mol):
                return
            ff = AllChem.UFFGetMoleculeForceField(mol, confId=0)
            if ff is None:
                return

            if capped_h_indices is None:
                movable_h = {i for i, sp in enumerate(species) if sp == "H"}
            else:
                movable_h = {i for i in capped_h_indices if 0 <= i < len(species) and species[i] == "H"}

            if not movable_h:
                return

            for i in range(n):
                if i not in movable_h:
                    ff.AddFixedPoint(i)

            def _parent_of(idx, snapshot):
                hp = np.asarray(snapshot[idx], dtype=float)
                best, who = float("inf"), None
                for j in range(n):
                    if j == idx or species[j] == "H":
                        continue
                    d = float(np.linalg.norm(np.asarray(snapshot[j], dtype=float) - hp))
                    if d < best:
                        best, who = d, j
                return who, best

            pre = [np.array(c, dtype=float) for c in coords]
            pre_parent = {i: _parent_of(i, pre) for i in movable_h}

            ff.Initialize()
            ff.Minimize(maxIts=max_iters)

            conf2 = mol.GetConformer(0)
            for i in range(n):
                p = conf2.GetAtomPosition(i)
                coords[i] = np.array([p.x, p.y, p.z], dtype=float)

            # UFF sees every bond as single and relaxes against that, which can
            # walk a hydrogen clean off its parent: on 1015 it pushed a methyl
            # cap 0.9 A, leaving the carbon with two hydrogens and the third
            # stranded 2.1 A away. Keep only the moves that still describe the
            # same bond.
            for i in movable_h:
                who, _ = pre_parent[i]
                if who is None:
                    continue
                d = float(np.linalg.norm(
                    np.asarray(coords[who], dtype=float)
                    - np.asarray(coords[i], dtype=float)
                ))
                if not self.is_valid_bond(species[who], "H", d):
                    coords[i] = pre[i]
        except Exception:
            return

    def enforce_sp2_capped_h_geometry(self, species, coords, capped_h_indices=None):
        if not species or not capped_h_indices:
            return

        def heavy_neighbors(idx):
            out = []
            ci = np.array(coords[idx], dtype=float)
            for j, sp in enumerate(species):
                if j == idx or sp == "H":
                    continue
                d = np.linalg.norm(ci - np.array(coords[j], dtype=float))
                if self.is_valid_bond(species[idx], sp, d):
                    out.append((j, d))
            out.sort(key=lambda x: x[1])
            return [j for j, _ in out]

        for hidx in capped_h_indices:
            if hidx < 0 or hidx >= len(species) or species[hidx] != "H":
                continue

            hpos = np.array(coords[hidx], dtype=float)
            parent = None
            best = 1e9
            for i, sp in enumerate(species):
                if sp == "H":
                    continue
                d = np.linalg.norm(hpos - np.array(coords[i], dtype=float))
                if self.is_valid_bond("H", sp, d) and d < best:
                    best = d
                    parent = i
            if parent is None or species[parent] not in ("C", "N"):
                continue

            # sp2 means exactly two sigma partners. With a third (a tertiary
            # amine N, an sp3 bridgehead C) -(u0 + u1) points straight down
            # that third bond: caps in ETIXIQ, PUWCUF, AMILUE landed 0.46-1.20 A
            # from it. Such a cap keeps its place_capping_h direction,
            # which follows the cut bond. A metal contact is not a sigma
            # partner, so it neither adds a third nor makes up a second.
            nbs = [j for j in heavy_neighbors(parent) if species[j] not in self.METALS]
            if len(nbs) != 2:
                continue

            h_nbs = 0
            ci = np.array(coords[parent], dtype=float)
            for j, spj in enumerate(species):
                if j == parent or spj != "H":
                    continue
                d = np.linalg.norm(ci - np.array(coords[j], dtype=float))
                if self.is_valid_bond(species[parent], "H", d):
                    h_nbs += 1
            if h_nbs >= 2:
                continue

            p = np.array(coords[parent], dtype=float)
            u = []
            for nb in nbs[:2]:
                v = np.array(coords[nb], dtype=float) - p
                nv = np.linalg.norm(v)
                if nv > 1e-10:
                    u.append(v / nv)
            if len(u) < 2:
                continue

            # sp2 direction at aromatic/phenyl carbon: opposite to sum of two sigma bonds
            dvec = -(u[0] + u[1])
            nd = np.linalg.norm(dvec)
            if nd < 1e-8:
                continue
            dvec = dvec / nd

            # --- GLOBAL AROMATIC PLANARITY ENFORCEMENT ---
            # To ensure the H is perfectly planar with the entire ring (e.g. phenyl),
            # we find all heavy atoms within 3 bonds to fit a best plane.
            def is_in_ring(idx):
                from collections import deque
                q = deque([(idx, [idx])])
                while q:
                    curr, path = q.popleft()
                    if len(path) > 8:
                        continue
                    for nb in heavy_neighbors(curr):
                        if len(path) > 2 and nb == idx:
                            return True
                        if nb not in path:
                            q.append((nb, path + [nb]))
                return False

            if is_in_ring(parent):
                from collections import deque
                q = deque([(parent, 0)])
                seen_heavy = {parent}
                ring_atoms = []
                while q:
                    curr, depth = q.popleft()
                    ring_atoms.append(curr)
                    if depth < 3:
                        for nb in heavy_neighbors(curr):
                            if nb not in seen_heavy:
                                seen_heavy.add(nb)
                                q.append((nb, depth + 1))
                
                if len(ring_atoms) >= 5:
                    pts = np.array([coords[idx] for idx in ring_atoms], dtype=float)
                    centroid = np.mean(pts, axis=0)
                    pts_centered = pts - centroid
                    _, _, vh = np.linalg.svd(pts_centered, full_matrices=False)
                    normal = vh[-1, :]
                    bisector = dvec
                    dvec = dvec - np.dot(dvec, normal) * normal
                    nd = np.linalg.norm(dvec)
                    if nd > 1e-8:
                        dvec = dvec / nd
                    # The bisector lies in the plane of the two ring bonds. A
                    # fitted plane far from it is not this ring's plane:
                    # disordered or fused atoms within 3 bonds tilted it.
                    max_tilt = self._SP2_PLANE_MAX_TILT
                    if max_tilt is not None and float(np.dot(dvec, bisector)) < np.cos(np.deg2rad(max_tilt)):
                        dvec = bisector
            # ---------------------------------------------

            bl = self.cap_bond_length(species[parent])
            coords[hidx] = self._clear_sp2_cap(species, coords, hidx, parent, nbs, u, bl, dvec)

    # Largest turn (degrees) the fitted ring plane may give an sp2 cap; None
    # leaves it unlimited, as COF and macromolecule output has always been.
    _SP2_PLANE_MAX_TILT = None

    # An sp2 cap is moved off its ideal bisector only when that lands closer
    # than this to an atom outside its own C(X)(Y)-H unit. Same 1.5 A that
    # place_capping_h demands of a new H, so this pass never undoes it.
    _SP2_CAP_CLEARANCE = 1.5

    def _clear_sp2_cap(self, species, coords, hidx, parent, nbs, u, bl, dvec):
        """Position for an sp2 cap: the ideal bisector, unless that is occupied.

        The bisector used to be written unconditionally, over a position
        place_capping_h had already deflected clear. Two cut carbons facing
        across a cleft (CADCOD, 2.09 A apart) or a parent H on the bisector
        (NUFBOH, QEWSAP) then put two hydrogens 0.50-0.66 A apart.

        A blocked cap first splays within its own sigma plane, up to 20
        degrees and smallest turn first, so it stays planar (the
        same search COF's _relieve_cap_clashes uses). Only if
        no splay clears 1.2 A - a genuine collision - does it fall back to the
        position it already had, and only when that one is roomier.
        """
        p = np.array(coords[parent], dtype=float)
        skip = {hidx, parent, *nbs}
        others = [np.asarray(coords[j], dtype=float) for j in range(len(species)) if j not in skip]

        def gap(pos):
            return min((float(np.linalg.norm(pos - q)) for q in others), default=float("inf"))

        ideal = p + bl * dvec
        best_pos, best_gap = ideal, gap(ideal)
        if best_gap >= self._SP2_CAP_CLEARANCE:
            return ideal
        nrm = np.cross(u[0], u[1])
        side = np.cross(nrm, dvec)
        if np.linalg.norm(nrm) > 1e-6 and np.linalg.norm(side) > 1e-6:
            side = side / np.linalg.norm(side)
            for deg in range(2, 21, 2):
                r = np.deg2rad(deg)
                # Both signs at each angle, roomier first: which one is "+"
                # depends on the order of two near-equal bond lengths, so it
                # must not decide anything.
                pair = []
                for s in (1.0, -1.0):
                    cand = p + bl * (np.cos(r) * dvec + s * np.sin(r) * side)
                    pair.append((gap(cand), cand))
                pair.sort(key=lambda x: -x[0])
                g, cand = pair[0]
                if g >= self._SP2_CAP_CLEARANCE:
                    return cand
                if g > best_gap + 1e-6:
                    best_pos, best_gap = cand, g
        if best_gap >= 1.2:
            return best_pos
        here = np.array(coords[hidx], dtype=float)
        if abs(float(np.linalg.norm(here - p)) - bl) < 0.05 and gap(here) > best_gap + 1e-6:
            return here
        return best_pos


    def enforce_capped_oh_geometry(self, species, coords, capped_h_indices=None):
        if not species or not capped_h_indices:
            return
        target_angle = np.deg2rad(109.5)
        oh_len = self.cap_bond_length("O")

        for hidx in capped_h_indices:
            if hidx < 0 or hidx >= len(species) or species[hidx] != "H":
                continue

            hpos = np.array(coords[hidx], dtype=float)
            parent_o = None
            best = float("inf")
            for i, sp in enumerate(species):
                if sp != "O":
                    continue
                d = np.linalg.norm(hpos - np.array(coords[i], dtype=float))
                if d < best and self.is_valid_bond("H", "O", d):
                    best = d
                    parent_o = i
            if parent_o is None:
                continue

            opos = np.array(coords[parent_o], dtype=float)
            heavy_neighbors = []
            for j, sp in enumerate(species):
                if j == parent_o or sp == "H":
                    continue
                d = np.linalg.norm(opos - np.array(coords[j], dtype=float))
                if self.is_valid_bond("O", sp, d):
                    heavy_neighbors.append((j, d))
            if not heavy_neighbors:
                continue
            heavy_neighbors.sort(key=lambda x: (species[x[0]] != "C", x[1]))

            anchor = heavy_neighbors[0][0]
            anchor_pos = np.array(coords[anchor], dtype=float)
            oa = anchor_pos - opos
            oa_norm = np.linalg.norm(oa)
            if oa_norm < 1e-12:
                continue
            e_a = oa / oa_norm

            plane_ref = None
            if species[anchor] == "C":
                best_ref = float("inf")
                for j, sp in enumerate(species):
                    if j in {parent_o, anchor} or sp == "H":
                        continue
                    d = np.linalg.norm(anchor_pos - np.array(coords[j], dtype=float))
                    if self.is_valid_bond("C", sp, d) and d < best_ref:
                        plane_ref = j
                        best_ref = d

            if plane_ref is not None:
                ref_vec = np.array(coords[plane_ref], dtype=float) - anchor_pos
                perp = ref_vec - np.dot(ref_vec, e_a) * e_a
                if np.linalg.norm(perp) > 1e-12:
                    e_p = -perp / np.linalg.norm(perp)
                else:
                    e_p, _ = self._orthonormal_basis(e_a)
            else:
                e_p, _ = self._orthonormal_basis(e_a)

            direction = np.cos(target_angle) * e_a + np.sin(target_angle) * e_p
            norm = np.linalg.norm(direction)
            if norm < 1e-12:
                continue
            candidate = opos + (direction / norm) * oh_len

            alt_direction = np.cos(target_angle) * e_a - np.sin(target_angle) * e_p
            alt_norm = np.linalg.norm(alt_direction)
            if alt_norm > 1e-12:
                alt = opos + (alt_direction / alt_norm) * oh_len

                def score(pos):
                    min_h = float("inf")
                    min_heavy = float("inf")
                    for k, sp in enumerate(species):
                        if k in {hidx, parent_o}:
                            continue
                        d = np.linalg.norm(pos - np.array(coords[k], dtype=float))
                        if sp == "H":
                            min_h = min(min_h, d)
                        else:
                            min_heavy = min(min_heavy, d)
                    return min_h, min_heavy

                if score(alt) > score(candidate):
                    candidate = alt

            if self._oh_azimuth_search:
                # Both of the in-plane choices can be bad. A hydroxyl capping
                # the geminal C(=N)(O) of 1050's node points its hydrogen
                # straight at the imine nitrogen, 1.42 A away. Sweep the cone
                # instead and keep whichever azimuth clears everything else
                # best, scoring by the nearest atom of any element rather than
                # hydrogens first.
                e_q = np.cross(e_a, e_p)
                nq = np.linalg.norm(e_q)
                if nq > 1e-12:
                    e_q = e_q / nq

                    def clearance(pos):
                        best = float("inf")
                        for k, spk in enumerate(species):
                            if k in {hidx, parent_o}:
                                continue
                            best = min(best, float(np.linalg.norm(
                                pos - np.asarray(coords[k], dtype=float))))
                        return best

                    best_pos, best_gap = candidate, clearance(candidate)
                    for phi in range(0, 360, 30):
                        r = np.deg2rad(phi)
                        d_vec = (np.cos(target_angle) * e_a
                                 + np.sin(target_angle)
                                 * (np.cos(r) * e_p + np.sin(r) * e_q))
                        nd = np.linalg.norm(d_vec)
                        if nd < 1e-12:
                            continue
                        pos = opos + (d_vec / nd) * oh_len
                        gap = clearance(pos)
                        if gap > best_gap:
                            best_pos, best_gap = pos, gap
                    candidate = best_pos

            coords[hidx] = candidate

    def enforce_single_molecule(self, species, coords, flags=None):
        """Keeps only the largest connected component in the molecule graph,
        removing any disjoint/floating solvent or sub-fragments.
        """
        import numpy as np
        from collections import deque
        n = len(species)
        if n <= 1:
            return (species, coords, flags) if flags is not None else (species, coords)
            
        adj = {i: [] for i in range(n)}
        for i in range(n):
            ci = np.array(coords[i], dtype=float)
            for j in range(i + 1, n):
                d = float(np.linalg.norm(ci - np.array(coords[j], dtype=float)))
                if self.is_valid_bond(species[i], species[j], d):
                    adj[i].append(j)
                    adj[j].append(i)
                    
        visited = set()
        components = []
        for i in range(n):
            if i not in visited:
                comp = []
                q = deque([i])
                visited.add(i)
                while q:
                    curr = q.popleft()
                    comp.append(curr)
                    for nb in adj[curr]:
                        if nb not in visited:
                            visited.add(nb)
                            q.append(nb)
                components.append(comp)
                
        if len(components) <= 1:
            return (species, coords, flags) if flags is not None else (species, coords)
            
        largest = set(max(components, key=len))
        
        new_sp = [s for i, s in enumerate(species) if i in largest]
        new_co = [c for i, c in enumerate(coords) if i in largest]
        
        if flags is not None:
            new_fl = [f for i, f in enumerate(flags) if i in largest]
            return new_sp, new_co, new_fl
        return new_sp, new_co

    def optimize_capped_h_geometry_only(self, species, coords, capped_h_indices=None):
        if not capped_h_indices:
            return
        capped_h_indices = [
            i for i in capped_h_indices
            if 0 <= i < len(species) and species[i] == "H"
        ]
        if not capped_h_indices:
            return
        self.enforce_sp2_capped_h_geometry(species, coords, capped_h_indices)
        self.enforce_capped_oh_geometry(species, coords, capped_h_indices)
        # Global rule: RDKit/UFF relaxation for capped H only, with all
        # non-capped atoms fixed.
        # RDKit can slightly pull aromatic C-H caps out of the phenyl plane;
        # enforce the final sp2 direction again before writing coordinates.
        self.enforce_sp2_capped_h_geometry(species, coords, capped_h_indices)
        self._fix_terminal_cap_geometry(species, coords, capped_h_indices)

    def _fix_terminal_cap_geometry(self, species, coords, capped_h_indices):
        """Hook: fix caps on atoms with a SINGLE heavy neighbour.

        No-op here, so MOF and macromolecule output is unchanged.
        COFFragmenter overrides it; see that docstring.
        """
        return


    @staticmethod
    def _classify_cap_removal_priority(h_idx, species, coords_arr):
        n = len(species)
        h_pos = coords_arr[h_idx]
        best_d, parent_idx = float("inf"), -1
        for j in range(n):
            if j == h_idx or species[j] == "H":
                continue
            d = float(np.linalg.norm(coords_arr[j] - h_pos))
            if d < best_d:
                best_d, parent_idx = d, j
        if parent_idx < 0 or best_d >= 1.5:
            return 0, "unknown"
        parent_sym = species[parent_idx]
        if parent_sym == "C":
            return 0, "carbon"
            
        h_neighbors = 0
        p_pos = coords_arr[parent_idx]
        for j in range(n):
            if species[j] == "H":
                if float(np.linalg.norm(coords_arr[j] - p_pos)) < 1.3:
                    h_neighbors += 1
        if parent_sym == "O" and h_neighbors >= 3:
            return 100, "overcoordinated-O"
            
        grandparents = []
        for j in range(n):
            if j == h_idx or j == parent_idx or species[j] == "H":
                continue
            d = float(np.linalg.norm(coords_arr[j] - p_pos))
            if d <= 2.2:
                grandparents.append((j, species[j], d))
        
        def _gp_o_count(gp_idx):
            gp_pos = coords_arr[gp_idx]
            count = 0
            for j in range(n):
                if j == gp_idx or j == parent_idx or species[j] != "O":
                    continue
                if float(np.linalg.norm(coords_arr[j] - gp_pos)) <= 1.5:
                    count += 1
            return count

        def _gp_heavy_count(gp_idx):
            gp_pos = coords_arr[gp_idx]
            count = 0
            for j in range(n):
                if j == gp_idx or j == parent_idx or species[j] == "H":
                    continue
                if float(np.linalg.norm(coords_arr[j] - gp_pos)) <= 1.8:
                    count += 1
            return count

        if parent_sym == "O":
            if not grandparents:
                return 30, "bare-O"
            gp_idx, gp_sym, _ = grandparents[0]
            if gp_sym == "C":
                n_o = _gp_o_count(gp_idx)
                if n_o >= 1:
                    return 80, "carboxylate"
                if _gp_heavy_count(gp_idx) >= 3:
                    return 60, "phenol"
                return 50, "alcohol"
            if gp_sym == "S":
                n_o = _gp_o_count(gp_idx)
                if n_o >= 2:
                    return 35, "sulfonate"
                return 70, "thiol"
            if gp_sym == "P":
                return 75, "phosphonate"
            return 40, f"O-on-{gp_sym}"
            
        if parent_sym == "N":
            if not grandparents:
                return 25, "bare-N"
            gp_idx, gp_sym, _ = grandparents[0]
            if gp_sym == "S":
                return 45, "sulfonamide"
            if gp_sym == "C":
                n_o = _gp_o_count(gp_idx)
                if n_o >= 1:
                    return 10, "amide"
            n_heavy = len(grandparents)
            if n_heavy == 1:
                return 20, "primary-amine"
            return 15, "secondary-amine"
            
        if parent_sym == "B":
            return 5, "boron"
            
        return 8, f"{parent_sym}-group"

    # Parity-repair policy. Defaults keep MOF and macromolecule behaviour
    # byte-identical; COFFragmenter overrides both.
    _prefer_h_addition_for_parity = False
    # Which elements may accept the parity-repair hydrogen, and whether the
    # narrow geometric filter around it applies. MOF keeps the original
    # behaviour; COFFragmenter widens both (see its overrides).
    _parity_add_eligible_elements = ("O", "N")
    _parity_strict_add_geometry = True
    _parity_add_validate = False
    # Sweep a capped hydroxyl around its cone for the roomiest azimuth. Off
    # here, so MOF and macromolecule keep the two-candidate choice.
    _oh_azimuth_search = False
    # Last-resort parity hydrogen with every clearance demand switched off. It
    # always "succeeds", so it can leave a hydrogen bonded to two atoms at
    # once; kept for MOF and macromolecule, where it has always run.
    _parity_add_allow_unvalidated = True

    def _can_accept_extra_h(self, idx, species, coords):
        """Hook: may this heavy atom take one more H? The base answer is yes,
        reproducing the previous behaviour; COFFragmenter checks bond order."""
        return True

    def prescan_parent(self, struct, max_report=6):
        """Hook: reject a parent whose own geometry cannot yield a valid
        fragment. Returns a list of (rule, detail); empty means fit to
        fragment. No-op here, so a subclass that has not opted in is
        unaffected. COFFragmenter and MOFFragmenter override it with their
        own rules and their own thresholds - the two are NOT interchangeable.
        """
        return []

    def _heteroatom_parity_repair(self, species, coords, capped_h_indices, label):
        """Hook: fix odd parity on a functional-group N/O first. None = not
        handled here. No-op for MOF and macromolecule; COFFragmenter overrides."""
        return None

    def _can_remove_cap_h(self, h_idx, species, coords):
        """Hook: may this capping hydrogen be stripped to fix odd-electron
        parity? The base answer is yes, reproducing the previous behaviour;
        COFFragmenter vetoes stripping a genuine single-cut cap.
        """
        return True

    def _parent_cut_deficit(self, idx, species, coords, local_heavy_degree):
        """Hook: how many capping H does a candidate O/N site in
        `_cap_open_oxygens` actually need?

        Returning None means "unknown - keep the previous fixed-one-H
        behaviour", which is exactly what MOF and macromolecule fragmentation
        have always done. COFFragmenter overrides it with
        `target_valence - _local_valence_used(idx)`, so a site whose retained
        bonds already satisfy it (a genuine carbonyl O) is left uncapped, and
        a site short by more than one gets exactly that many H. The count is
        read from the retained bonds' own lengths, which are the parent's.
        """
        return None

    def _dedupe_superimposed_atoms(self, species, coords, capped_h_indices, label=""):
        """No-op for MOFs. COFFragmenter overrides it; see that docstring."""
        return species, coords, capped_h_indices

    def _recap_after_dedupe(self, species, coords, capped_h_indices):
        """Hook: re-cap sites exposed when a duplicate atom was dropped.

        No-op here, so MOF and macromolecule output is unchanged.
        COFFragmenter overrides it; see that docstring.
        """
        return species, coords, capped_h_indices

    def _drop_caps_on_saturated_n(self, species, coords, capped_h_indices, label=""):
        """Hook: remove caps that over-fill a nitrogen. No-op here, so COF and
        macromolecule output is unchanged; MOFFragmenter overrides it."""
        return species, coords, capped_h_indices

    def _carboxylate_cap_veto(self, i, species, coords, pending=None):
        """Hook: skip the cap on O `i` because its carboxylate sibling O takes
        the one acid H. No-op here, so COF and macromolecule output is
        unchanged; MOFFragmenter overrides it."""
        return False

    def _balance_formal_charge(self, species, coords, capped_h_indices, label=""):
        """Hook: make the fragment's formal charge zero. Returns (species,
        coords, capped_h, balanced). No-op here, so COF and macromolecule
        output is unchanged; MOFFragmenter overrides it."""
        return species, coords, capped_h_indices, False

    def fix_odd_electron_multiplicity(self, species, coords, capped_h_indices, label):
        species, coords, capped_h_indices = self._drop_caps_on_saturated_n(
            species, coords, capped_h_indices, label=label
        )
        species, coords, capped_h_indices, balanced = self._balance_formal_charge(
            species, coords, capped_h_indices, label=label
        )
        if balanced:
            # Net zero and closed-shell organic parts: any odd count left
            # belongs to the metal (Cu(II) d9) and moving an H would only make
            # the fragment charged again. The writer judges the parity.
            return species, coords, capped_h_indices
        _n_before_dedupe = len(species)
        species, coords, capped_h_indices = self._dedupe_superimposed_atoms(
            species, coords, capped_h_indices, label=label
        )
        if len(species) != _n_before_dedupe:
            species, coords, capped_h_indices = self._recap_after_dedupe(
                species, coords, capped_h_indices
            )
        z_sum = self._parity_z_sum(species)
        if z_sum % 2 == 0:
            return species, coords, capped_h_indices

        repaired = self._heteroatom_parity_repair(species, coords, capped_h_indices, label)
        if repaired is not None:
            return repaired

        n = len(species)
        coords_arr = np.array(coords, dtype=float)
        
        def _heavy_and_h_nbs(atom_idx):
            pos = coords_arr[atom_idx]
            heavy, h_nb = [], []
            for j in range(n):
                if j == atom_idx:
                    continue
                d = float(np.linalg.norm(coords_arr[j] - pos))
                if species[j] == "H":
                    if d < 1.3:
                        h_nb.append(j)
                elif species[j] in self.METALS:
                    # Metal contacts keep the previous 2.2 A rule.
                    if d < 2.2:
                        heavy.append(j)
                elif self.is_valid_bond(species[atom_idx], species[j], d):
                    # Non-metal neighbours are BONDED neighbours. A flat 2.2 A
                    # also caught the 1,3 atom across a five-membered ring:
                    # NIFSED's 2-methylimidazolate N sees the far ring carbon
                    # at 2.1985 A, so the N looked three-connected, no H could
                    # be added, and the linker stayed a radical - while the
                    # same linker in MECWEX (2.204 A) was repaired.
                    heavy.append(j)
            return heavy, h_nb

        _ADD_ELIGIBLE = set(self._parity_add_eligible_elements)
        add_candidates = []
        for i, sym in enumerate(species):
            if sym not in _ADD_ELIGIBLE:
                continue
            heavy_nbs, h_nbs = _heavy_and_h_nbs(i)
            if self._parity_strict_add_geometry:
                if len(h_nbs) > 0:
                    continue
                if sym == "O" and len(heavy_nbs) != 1:
                    continue
                if sym == "N" and len(heavy_nbs) != 2:
                    continue
            elif not heavy_nbs:
                # No anchor to point the new bond away from.
                continue
            if not self._can_accept_extra_h(i, species, coords):
                continue
                
            simulated_coords = np.vstack([coords_arr, coords_arr[i] + [0, 0, 1.0]])
            score, group = self._classify_cap_removal_priority(n, species + ["H"], simulated_coords)
            add_candidates.append((score, i, group, heavy_nbs))
            

        # Adding a hydrogen leaves every existing atom valence-complete, whereas
        # removing one necessarily creates an under-coordinated site: stripping
        # the single H off an aldimine Ar-CH=NH leaves a nitrene, the worst
        # possible reference geometry. So when some atom can genuinely take
        # another H, prefer that and fall back to removal only when none can.
        removal_candidates = []
        for h_idx in capped_h_indices:
            score, group = self._classify_cap_removal_priority(h_idx, species, coords_arr)
            if score > 0 and self._can_remove_cap_h(h_idx, species, coords_arr):
                removal_candidates.append((score, h_idx, group))
                
        if removal_candidates and not (self._prefer_h_addition_for_parity and add_candidates):
            removal_candidates.sort(key=lambda x: x[0], reverse=True)
            score, target_idx, group = removal_candidates[0]
            
            p_sym = "unknown"
            for j in range(n):
                if species[j] != "H" and float(np.linalg.norm(coords_arr[j] - coords_arr[target_idx])) < 1.5:
                    p_sym = species[j]
                    break
                    
            print(f"QM-Fix [{group}]: Removed capping H from {p_sym}[{target_idx}] (priority={score}) to achieve even electron count for '{label}'.")
            
            keep = [i for i in range(n) if i != target_idx]
            species = [species[i] for i in keep]
            coords = [coords[i] for i in keep]
            new_caps = [i for i in capped_h_indices if i != target_idx]
            capped_h_indices = [i - 1 if i > target_idx else i for i in new_caps]
            return species, coords, capped_h_indices
            
        if add_candidates and self._parity_add_validate:
            # Widening the candidate set is only safe if the hydrogen actually
            # lands somewhere sane. The escalating fallback below ends at
            # min_hh=0/min_heavy=0, which always "succeeds" by dropping the new
            # H onto an existing atom - that turned 39 odd-electron fragments
            # into 24 over-coordinated ones, H(CC) alone going 1 -> 17.
            #
            # A bonded-distance check alone is still not enough: place_capping_h
            # honours min_hh=1.5 by putting the new H exactly 1.51 A from its
            # nearest neighbour, which is a clash rather than a structure, and
            # that cost 23 newly clashing frames. So candidates are walked in
            # priority order twice - first demanding real van der Waals
            # clearance, then accepting a tight site - because an even electron
            # count still beats a close contact.
            add_candidates.sort(key=lambda x: x[0], reverse=True)
            for clearance in (1.8, 1.5):
                for score, target_idx, group, heavy_nbs in add_candidates:
                    target_sym = species[target_idx]
                    parent_pos = coords_arr[target_idx]
                    if len(heavy_nbs) == 1:
                        vec = parent_pos - coords_arr[heavy_nbs[0]]
                        nn = np.linalg.norm(vec)
                        base_vec = vec / nn if nn > 1e-9 else np.array([0.0, 0.0, 1.0])
                    else:
                        vecs = [parent_pos - coords_arr[nb] for nb in heavy_nbs]
                        avg = np.mean(vecs, axis=0)
                        nn = np.linalg.norm(avg)
                        base_vec = avg / nn if nn > 1e-9 else np.array([0.0, 0.0, 1.0])
                    bl = self.cap_bond_length(target_sym)
                    before = len(species)
                    for mhh in (1.5, 1.2, 1.0):
                        self.place_capping_h(target_idx, base_vec, bl, species, coords,
                                             min_hh=mhh, capped_h_flags=None)
                        if len(species) > before:
                            break
                    if len(species) == before:
                        continue
                    new_idx = len(species) - 1
                    new_pos = np.asarray(coords[new_idx], dtype=float)
                    contacts = sum(
                        1 for j in range(len(species))
                        if j != new_idx
                        and self.is_valid_bond(
                            species[j], "H",
                            float(np.linalg.norm(np.asarray(coords[j], dtype=float) - new_pos)),
                        )
                    )
                    nearest = min(
                        (
                            float(np.linalg.norm(np.asarray(coords[j], dtype=float) - new_pos))
                            for j in range(len(species))
                            if j != new_idx and j != target_idx
                        ),
                        default=float("inf"),
                    )
                    if contacts != 1 or nearest < clearance:
                        species.pop()
                        coords.pop()
                        continue
                    capped_h_indices.append(new_idx)
                    print(f"QM-Fix [{group}]: Added H to {target_sym}[{target_idx}] "
                          f"to achieve even electron count for '{label}' "
                          f"(clearance {nearest:.2f} A).")
                    return species, coords, capped_h_indices
        if add_candidates and self._parity_add_allow_unvalidated:
            add_candidates.sort(key=lambda x: x[0], reverse=True)
            score, target_idx, group, heavy_nbs = add_candidates[0]
            target_sym = species[target_idx]
            
            parent_pos = coords_arr[target_idx]
            if len(heavy_nbs) == 1:
                vec = parent_pos - coords_arr[heavy_nbs[0]]
                nn = np.linalg.norm(vec)
                base_vec = vec / nn if nn > 1e-9 else np.array([0.0, 0.0, 1.0])
            else:
                vecs = [parent_pos - coords_arr[nb] for nb in heavy_nbs]
                avg = np.mean(vecs, axis=0)
                nn = np.linalg.norm(avg)
                base_vec = avg / nn if nn > 1e-9 else np.array([0.0, 0.0, 1.0])
                
            bl = self.cap_bond_length(target_sym)
            before = len(species)
            self.place_capping_h(target_idx, base_vec, bl, species, coords, min_hh=1.5, capped_h_flags=None)
            if len(species) == before:
                self.place_capping_h(target_idx, base_vec, bl, species, coords, min_hh=1.0, capped_h_flags=None)
            if len(species) == before:
                self.place_capping_h(target_idx, base_vec, bl, species, coords, min_hh=0.5, capped_h_flags=None)
            if len(species) == before:
                self.place_capping_h(target_idx, base_vec, bl, species, coords, min_hh=0.0, min_heavy=0.0, min_o_contact=0.0, capped_h_flags=None)
            
            if len(species) > before:
                capped_h_indices.append(len(species) - 1)
                print(f"QM-Fix [{group}]: Added H to {target_sym}[{target_idx}] (no removable non-C capping H found) to achieve even electron count for '{label}'.")
                return species, coords, capped_h_indices
                
        print(f"[QM WARNING] Fragment '{label}': could not automatically fix odd electron count (Z_sum={z_sum}). Manual inspection needed.")
        return species, coords, capped_h_indices

    @staticmethod
    def _chemical_identity_key(species, coords, decimals=1):
        """Chemical duplicate key based on heavy-atom formula only.
        Used WITHIN one structure (repeated blocks, before capping). The
        collections compare frames ACROSS structures with `_collection_key`:
        the heavy formula alone made different molecules collide.
        Hydrogen atoms are excluded so that minor H-capping differences
        do not make otherwise identical skeletons appear unique.
        Pairwise distances are intentionally not used because small
        lattice parameter shifts across CIF files cause systematic
        distance deviations that defeat histogram binning."""
        species = [str(sp) for sp in species]
        # Filter to heavy atoms only
        heavy_species = [sp for sp in species if sp != "H"]
        if not heavy_species:
            return (("H", len(species)),)
        counts = tuple(sorted((sp, heavy_species.count(sp)) for sp in set(heavy_species)))
        return counts

    def _skip_saturated_h_cap(self, idx, species, coords):
        """Hook: veto an H cap in `_cap_open_oxygens` on an already-saturated atom.

        Returns False here so MOF and macromolecule fragmentation keep their
        existing behaviour exactly; `COFFragmenter` overrides it.
        """
        return False

    # A carbon whose two sigma bonds are within 15 deg of linear is sp.
    _SP_COS = float(np.cos(np.deg2rad(165.0)))

    def _is_complete_sp_atom(self, idx, species, coords):
        """Is `idx` an sp atom whose valence is already complete?

        * C with exactly two non-metal heavy partners, within 15 deg of
          linear: alkyne (R-C#C-R), nitrile C (R-C#N) or cumulene C. Three
          sigma-plus-pi valences to one partner and one to the other use all
          four, so there is no site for an H.
        * N whose only non-metal heavy partner is such a carbon, at the
          shorter of that carbon's two bonds: nitrile N. A metal it donated
          to is not a partner; losing that metal leaves a neutral nitrile,
          not an N that lost a sigma bond.

        Angles, not absolute lengths (like COFFragmenter's nitrile test;
        only the nitrile N compares its carbon's two bonds): an aromatic edge C
        that lost its H has the same two partners and no H, but at ~120 deg,
        and disordered vinylene/imine CIFs draw C=C at 1.11-1.25 A with their
        own H at 115-134 deg, so a length test would misread them. In the
        1110-Zn output every alkyne C sits at 165-180 deg and nothing lies
        between 134 and 165 deg.

        Not covered: isonitrile N (R-N#C, two partners), cyanide bridges
        (C and N with one partner each), allenes with H on the outer C.
        """
        sp = species[idx]
        if sp not in ("C", "N"):
            return False

        def partners(k):
            pk = np.asarray(coords[k], dtype=float)
            return [j for j, sj in enumerate(species)
                    if j != k and sj != "H" and sj not in self.METALS
                    and self.is_valid_bond(species[k], sj,
                                           float(np.linalg.norm(pk - np.asarray(coords[j], dtype=float))))]

        def linear_c(k, nb):
            if species[k] != "C" or len(nb) != 2:
                return False
            pk = np.asarray(coords[k], dtype=float)
            u = np.asarray(coords[nb[0]], dtype=float) - pk
            v = np.asarray(coords[nb[1]], dtype=float) - pk
            cos = float(np.dot(u, v)) / (np.linalg.norm(u) * np.linalg.norm(v))
            return round(cos, 9) <= self._SP_COS

        nb = partners(idx)
        if sp == "C":
            return linear_c(idx, nb)
        if len(nb) != 1:
            return False
        c = nb[0]
        cnb = partners(c)
        if not linear_c(c, cnb):
            return False
        # The triple bond is the shorter of the carbon's two. One arm of a
        # cut dicyanamide, N-C#N (1.30 / 1.15 A, FALROB, JIQCUK), is linear
        # too, but its central N lost a C and needs its cap; a symmetric
        # N=C=N has no triple end at all. Comparing two bonds on one atom
        # holds for models that draw the nitrile long (COF 903: 1.38 A).
        pc = np.asarray(coords[c], dtype=float)
        d = {j: round(float(np.linalg.norm(pc - np.asarray(coords[j], dtype=float))), 3) for j in cnb}
        other = [j for j in cnb if j != idx][0]
        return d[idx] < d[other]

    def _parent_unfilled_sigma_sites(self, idx, species, coords):
        """Hook: directions in which an N/O that lost a sigma bond to the cut
        needs a capping hydrogen, read from the periodic parent.

        None means "no parent knowledge - decide as before", which is what MOF
        and macromolecule fragmentation have always done. COFFragmenter
        overrides it; see that docstring.
        """
        return None

    def _carries_hydrogen(self, idx, species, coords):
        """Hook: does this heavy atom already have a hydrogen on it?

        The base answer uses the fixed cutoffs this method has always used.
        COFFragmenter overrides it; see that docstring.
        """
        sp = species[idx]
        pos = np.array(coords[idx], dtype=float)
        h_cut = 1.25 if sp in {"N", "O"} else 1.20
        return any(
            spj == "H" and np.linalg.norm(pos - np.array(coords[j], dtype=float)) <= h_cut
            for j, spj in enumerate(species)
        )

    def _place_cap_h(self, parent_idx, base_vec, bl, species, coords, capped_h_flags):
        """Hook: place one capping hydrogen. Base keeps the previous call."""
        before = len(species)
        self.place_capping_h(parent_idx, base_vec, bl, species, coords,
                             min_hh=1.5, capped_h_flags=capped_h_flags)
        return len(species) > before

    def _cap_open_oxygens(self, species, coords, capped_h_flags):
        heavy_idx = [i for i, sp in enumerate(species) if sp != "H"]
        for i in list(heavy_idx):
            if i >= len(species) or species[i] not in {"O", "N", "C"}:
                continue
            sp = species[i]
            pos = np.array(coords[i], dtype=float)
            if sp in {"N", "O"}:
                sigma_dirs = self._parent_unfilled_sigma_sites(i, species, coords)
                if sigma_dirs is not None:
                    for vec in sigma_dirs:
                        self._place_cap_h(i, vec, self.cap_bond_length(sp),
                                          species, coords, capped_h_flags)
                    continue
            if self._carries_hydrogen(i, species, coords):
                continue
            if sp == "O" and self._oxygen_protonated(i, species, coords):
                continue
            if sp == "O" and self._carboxylate_cap_veto(i, species, coords):
                continue

            heavy_neighbors = []
            for j, spj in enumerate(species):
                if i == j or spj == "H":
                    continue
                d = np.linalg.norm(pos - np.array(coords[j], dtype=float))
                if self.is_valid_bond(sp, spj, d):
                    heavy_neighbors.append(j)

            if self._skip_saturated_h_cap(i, species, coords):
                continue

            n_caps = 1
            if sp == "O":
                if len(heavy_neighbors) != 1 or species[heavy_neighbors[0]] not in {"C", "B", "Si", "P", "S", "N"}:
                    continue
                base = pos - np.array(coords[heavy_neighbors[0]], dtype=float)
                # Valence-aware cap count: the shortfall between this
                # element's target valence and what its retained bonds
                # already use tells us exactly how many H are missing,
                # rather than always guessing one. An atom whose retained
                # bonds already satisfy it was never cut (e.g. a genuine
                # carbonyl O) and is left uncapped.
                deficit = self._parent_cut_deficit(i, species, coords, len(heavy_neighbors))
                if deficit is not None:
                    if deficit <= 0:
                        continue
                    n_caps = deficit
            elif sp == "N":
                if len(heavy_neighbors) != 1 or species[heavy_neighbors[0]] not in {"C", "N"}:
                    continue
                base = pos - np.array(coords[heavy_neighbors[0]], dtype=float)
                deficit = self._parent_cut_deficit(i, species, coords, len(heavy_neighbors))
                if deficit is not None:
                    if deficit <= 0:
                        continue
                    n_caps = deficit
            else:
                # Phenyl/aromatic edge C: two retained heavy neighbors but no H.
                # Avoid carbonyl-like C by requiring C/N neighbors only.
                if len(heavy_neighbors) != 2:
                    continue
                if not all(species[j] in {"C", "N"} for j in heavy_neighbors):
                    continue
                base = np.zeros(3)
                for nb in heavy_neighbors:
                    base -= np.array(coords[nb], dtype=float) - pos
                if np.linalg.norm(base) < 1e-12:
                    base = pos - np.mean([np.array(coords[nb], dtype=float) for nb in heavy_neighbors], axis=0)

            for _ in range(n_caps):
                placed = self._place_cap_h(i, base, self.cap_bond_length(sp),
                                           species, coords, capped_h_flags)
                if not placed and np.linalg.norm(base) > 1e-12:
                    placed = self._place_cap_h(i, -base, self.cap_bond_length(sp),
                                      species, coords, capped_h_flags)
                if not placed:
                    break

    def _make_qm_ready_linker(self, species, coords, label="only_linker"):
        species_copy = list(species)
        coords_copy = [np.array(c, dtype=float) for c in coords]
        capped_h_flags = [False] * len(species_copy)
        
        self._cap_open_oxygens(species_copy, coords_copy, capped_h_flags)
        
        capped_h_indices = [idx for idx, flag in enumerate(capped_h_flags) if flag and species_copy[idx] == "H"]
        self.optimize_capped_h_geometry_only(species_copy, coords_copy, capped_h_indices)
        
        species_copy, coords_copy, capped_h_indices = self.fix_odd_electron_multiplicity(
            species_copy, coords_copy, capped_h_indices, label=label
        )
        return FragmentResult(species=species_copy, coords=coords_copy,
                              capped_h=list(capped_h_indices))

    # MOF linkers are organic by definition, so metals are stripped from
    # exported blocks. COFFragmenter overrides: a macrocycle metal (ZnPc,
    # CoPor) belongs to its building block.
    _KEEP_METALS_IN_BLOCKS = False
    # MOF parity counts every atom (unchanged). COFFragmenter counts only the
    # non-metal atoms; see _ligand_electron_count.
    _PARITY_IGNORES_METALS = False

    @classmethod
    def _parity_z_sum(cls, species):
        """Electron count the parity repair must make even for this class.
        The MOF open-shell quarantine judges with the same number."""
        return sum(_PARITY_Z.get(s, 6) for s in species
                   if not (cls._PARITY_IGNORES_METALS and s in cls.METALS))

    def _clean_linker_molecule(self, species, coords, orig_indices=None):
        species = [str(s) for s in species]
        coords = [np.array(c, dtype=float) for c in coords]

        org_idx = [i for i, s in enumerate(species)
                   if self._KEEP_METALS_IN_BLOCKS or s not in self.METALS]
        if not org_idx:
            return [], []
            
        org_species = [species[i] for i in org_idx]
        org_coords = [coords[i] for i in org_idx]
        org_orig_indices = [orig_indices[i] for i in org_idx] if orig_indices else None
        
        if len(org_species) <= 1:
            return org_species, org_coords
            
        graph = [[] for _ in range(len(org_species))]
        for i in range(len(org_species)):
            for j in range(i + 1, len(org_species)):
                d = float(np.linalg.norm(org_coords[i] - org_coords[j]))
                if self.is_valid_bond(org_species[i], org_species[j], d):
                    graph[i].append((j, org_coords[j] - org_coords[i]))
                    graph[j].append((i, org_coords[i] - org_coords[j]))
                    
        visited = set()
        components = []
        for i in range(len(org_species)):
            if i in visited:
                continue
            comp_idx = []
            comp_coords = {}
            q = deque([i])
            visited.add(i)
            comp_coords[i] = org_coords[i]
            
            while q:
                u = q.popleft()
                comp_idx.append(u)
                for v, shift in graph[u]:
                    if v not in visited:
                        visited.add(v)
                        comp_coords[v] = comp_coords[u] + shift
                        q.append(v)
            components.append((comp_idx, comp_coords))
            
        largest_comp_idx, largest_comp_coords = max(components, key=lambda x: len(x[0]))
        
        sorted_comp_idx = sorted(largest_comp_idx)
        clean_species = [org_species[i] for i in sorted_comp_idx]
        clean_coords = [largest_comp_coords[i] for i in sorted_comp_idx]
        clean_orig_indices = [org_orig_indices[i] for i in sorted_comp_idx] if org_orig_indices else None
        
        if clean_orig_indices and hasattr(self, "structure") and self.structure:
            orig_heavy_deg = {}
            for oi in clean_orig_indices:
                neighs = self.structure.get_neighbors(self.structure[oi], r=2.2)
                orig_heavy_deg[oi] = sum(1 for n in neighs if n.specie.symbol not in self.METALS and n.specie.symbol != "H")
            
            boundary_indices = []
            for i, oi in enumerate(clean_orig_indices):
                sp = clean_species[i]
                if sp in {"C", "N", "O"}:
                    linker_heavy_deg = sum(
                        1 for j, sp_j in enumerate(clean_species) 
                        if sp_j != "H" and np.linalg.norm(clean_coords[i] - clean_coords[j]) <= 2.2 and i != j
                    )
                    if orig_heavy_deg.get(oi, 0) > linker_heavy_deg:
                        boundary_indices.append(i)
            
            to_remove = set()
            for bi in boundary_indices:
                bi_coords = clean_coords[bi]
                for j, sp_j in enumerate(clean_species):
                    if sp_j == "H":
                        d = np.linalg.norm(bi_coords - clean_coords[j])
                        if d <= 1.25:
                            to_remove.add(j)
            
            if to_remove:
                clean_species = [sp for idx, sp in enumerate(clean_species) if idx not in to_remove]
                clean_coords = [co for idx, co in enumerate(clean_coords) if idx not in to_remove]
                
        return clean_species, clean_coords

    # Keep an atom that joins two kept groups (the CH2 of malonate or
    # phosphonoacetate, the O of a diphenyl ether held at both ends). Cutting it
    # leaves two caps pointing at the same empty spot from 2.5 A, and turns one
    # chelating ligand into two molecules. Longer chains are cut as before:
    # their caps point at different atoms.
    _KEEP_SINGLE_ATOM_BRIDGES = False

    def _get_first_ring_keep_heavy(self, hadj, bridge_atoms, species_map=None):
        ring_edges = set()
        ring_nodes = set()
        for u in hadj:
            q = deque([(u, [u])])
            while q:
                curr, path = q.popleft()
                if len(path) > 9: # up to 8-membered rings
                    continue
                for nb in hadj.get(curr, []):
                    if nb == u and len(path) > 2:
                        for i in range(len(path)-1):
                            a, b = path[i], path[i+1]
                            ring_edges.add((min(a,b), max(a,b)))
                            ring_nodes.add(a)
                            ring_nodes.add(b)
                        ring_edges.add((min(path[-1], u), max(path[-1], u)))
                    elif nb not in path:
                        q.append((nb, path + [nb]))

        keep_atoms = set(bridge_atoms)
        first_layer = set()
        for ba in bridge_atoms:
            for nb in hadj.get(ba, []):
                first_layer.add(nb)
        keep_atoms.update(first_layer)

        for fl in first_layer:
            q = deque([(fl, [fl])])
            seen = {fl}
            path_to_ring = []
            ring_target = None
            while q:
                curr, path = q.popleft()
                if curr in ring_nodes:
                    path_to_ring = path
                    ring_target = curr
                    break
                for nb in hadj.get(curr, []):
                    if nb not in seen:
                        seen.add(nb)
                        q.append((nb, path + [nb]))
            
            if ring_target is not None:
                keep_atoms.update(path_to_ring)
                comp = {ring_target}
                cq = deque([ring_target])
                while cq:
                    c = cq.popleft()
                    for nb in hadj.get(c, []):
                        if nb not in comp:
                            if (min(c,nb), max(c,nb)) in ring_edges:
                                comp.add(nb)
                                cq.append(nb)
                keep_atoms.update(comp)

        if self._KEEP_SINGLE_ATOM_BRIDGES:
            keep_atoms.update(
                a for a in hadj if a not in keep_atoms
                and (species_map is None or species_map.get(a) != "H")
                and sum(1 for nb in hadj[a] if nb in keep_atoms) >= 2)

        # Carboxylate/phosphonate/sulfonate preservation:
        # Do a single-pass expansion to retain O/S/P/N atoms that are directly bonded
        # to any already-kept C/Si/B atom. This ensures both oxygens of a -COOH group
        # (the bridge O and the =O / -OH) are always kept when the carboxylate C is kept.
        if species_map is not None:
            _carbon_like = {"C", "Si", "B"}
            _hetero = {"O", "S", "P", "N"}
            extra = set()
            for u in list(keep_atoms):
                for nb in hadj.get(u, []):
                    if nb not in keep_atoms:
                        sp_nb = species_map.get(nb)
                        if sp_nb in _hetero and species_map.get(u) in _carbon_like:
                            extra.add(nb)
                        elif sp_nb == "H":
                            extra.add(nb)
            keep_atoms.update(extra)
            # A kept P or S is the centre of a phosphonate/sulfonate: its
            # oxygens belong to the same coordinating group, exactly as both O
            # of a carboxylate do. The pass above only looked outward from
            # C/Si/B, so Min kept the P of RAXCAW/XOJWID's phosphonates, cut
            # their other oxygens, and capped the P with H instead.
            _oxo_centres = {"P", "S"}
            extra = {nb for u in keep_atoms if species_map.get(u) in _oxo_centres
                     for nb in hadj.get(u, [])
                     if nb not in keep_atoms and species_map.get(nb) == "O"}
            keep_atoms.update(extra)

        return keep_atoms

    def _first_connected_ring_fragment(self, linker_species, linker_coords, node_species, node_coords):
        heavy = [i for i, sp in enumerate(linker_species) if sp != "H"]
        if not heavy:
            return [], [], []

        hadj = {i: [] for i in heavy}
        for a in range(len(heavy)):
            i = heavy[a]
            ci = np.array(linker_coords[i], dtype=float)
            for b in range(a + 1, len(heavy)):
                j = heavy[b]
                d = np.linalg.norm(ci - np.array(linker_coords[j], dtype=float))
                if self.is_valid_bond(linker_species[i], linker_species[j], d):
                    hadj[i].append(j)
                    hadj[j].append(i)

        bridge_atoms = set()
        for i in heavy:
            ci = np.array(linker_coords[i], dtype=float)
            for nsp, nco in zip(node_species, node_coords):
                d = np.linalg.norm(ci - np.array(nco, dtype=float))
                if self.is_valid_bond(linker_species[i], nsp, d):
                    bridge_atoms.add(i)
                    break
        if not bridge_atoms:
            return [], [], []

        keep_heavy = self._get_first_ring_keep_heavy(
            hadj, bridge_atoms,
            species_map={i: linker_species[i] for i in heavy}
        )

        removed_nbr_count = {i: sum(1 for nb in hadj.get(i, []) if nb not in keep_heavy) for i in keep_heavy}

        keep = set(keep_heavy)
        for i, sp in enumerate(linker_species):
            if sp != "H":
                continue
            hpos = np.array(linker_coords[i], dtype=float)
            for j in keep_heavy:
                d = np.linalg.norm(hpos - np.array(linker_coords[j], dtype=float))
                if self.is_valid_bond("H", linker_species[j], d):
                    keep.add(i)
                    break

        ordered = [i for i in range(len(linker_species)) if i in keep]
        out_species = [linker_species[i] for i in ordered]
        out_coords = [np.array(linker_coords[i], dtype=float) for i in ordered]
        out_flags = [False] * len(out_species)
        old_to_new = {old_i: new_i for new_i, old_i in enumerate(ordered)}

        # Cap aromatic/connector carbons that became unsaturated when the
        # partial linker branch was trimmed to the first connected ring.
        for old_i, n_removed in removed_nbr_count.items():
            if n_removed <= 0 or linker_species[old_i] != "C":
                continue
            new_i = old_to_new.get(old_i)
            if new_i is None:
                continue

            cpos = np.array(out_coords[new_i], dtype=float)
            heavy_nbs = []
            h_nbs = 0
            for j, sp in enumerate(out_species):
                if j == new_i:
                    continue
                d = np.linalg.norm(cpos - np.array(out_coords[j], dtype=float))
                if sp == "H" and self.is_valid_bond("C", "H", d):
                    h_nbs += 1
                elif sp != "H" and self.is_valid_bond("C", sp, d):
                    heavy_nbs.append(j)

            # Aromatic/linker carbons should not be left below valence 3 in
            # these first-ring partial branches. Add at most the number of
            # heavy neighbors lost during trimming.
            n_cap = min(n_removed, max(0, 3 - len(heavy_nbs) - h_nbs))
            for _ in range(n_cap):
                base = np.zeros(3)
                if heavy_nbs:
                    for nb in heavy_nbs:
                        base -= np.array(out_coords[nb], dtype=float) - cpos
                else:
                    base = np.array([1.0, 0.0, 0.0])
                before = len(out_species)
                self.place_capping_h(new_i, base, self.cap_bond_length("C"), out_species, out_coords, min_hh=1.5, capped_h_flags=out_flags)
                if len(out_species) == before:
                    break
                h_nbs += 1

        return out_species, out_coords, out_flags

class MOFFragmenter(BaseFragmenter):
    METALS = {"Mg", "Zn", "Cu", "Fe", "Co", "Ni", "Mn", "Zr", "Ti", "V", "Cr", "Al"}
    LARGE_NON_METALS = {"Br", "I", "S", "P", "Cl"}
    # Supercell sizes (A) tried in turn until the fragment no longer reaches
    # its own image; nearly all fit in the first.
    _SUPERCELL_REPEATS = (30.0, 45.0, 60.0)
    _fragment_wraps = False

    def _unwrap_hydrogens(self, struct):
        try:
            lattice = struct.lattice
            heavy_indices = [i for i, s in enumerate(struct) if s.species_string != "H"]
            h_indices = [i for i, s in enumerate(struct) if s.species_string == "H"]
            if not heavy_indices or not h_indices:
                return struct
            for hi in h_indices:
                h_site = struct[hi]
                best_d = float("inf")
                best_heavy = None
                for i in heavy_indices:
                    d = struct.get_distance(hi, i)
                    if d < best_d:
                        best_d = d
                        best_heavy = i
                if best_heavy is not None and best_d < 1.35:
                    heavy_site = struct[best_heavy]
                    cart_d = np.linalg.norm(h_site.coords - heavy_site.coords)
                    if cart_d > 1.35:
                        frac_diff = h_site.frac_coords - heavy_site.frac_coords
                        shift = np.round(frac_diff)
                        new_frac = h_site.frac_coords - shift
                        struct.replace(hi, h_site.species, new_frac, coords_are_cartesian=False)
            return struct
        except Exception:
            return struct

    def _load_clean_structure(self, mof_path):
        try:
            struct = Structure.from_file(mof_path, occupancy_tolerance=100.0)
            to_keep = []
            for i in range(len(struct)):
                dup = False
                for kept in to_keep:
                    d = struct.get_distance(i, kept)
                    if d < 0.8:
                        dup = True
                        break
                if not dup:
                    to_keep.append(i)
            struct = Structure.from_sites([struct[idx] for idx in to_keep])
            struct = self._unwrap_hydrogens(struct)
            return struct
        except Exception:
            return None

    def is_valid_bond(self, s1_str, s2_str, dist):
        if s1_str in self.METALS or s2_str in self.METALS:
            if "C" in (s1_str, s2_str) or "H" in (s1_str, s2_str):
                return False
            return dist < 2.6
        if "H" in (s1_str, s2_str):
            other = s2_str if s1_str == "H" else s1_str
            # P-H (~1.42 A) and S-H (~1.34 A) are longer than the 1.2 A that
            # suits C/N/O-H. At 1.2 a correctly placed P/S cap - and the real
            # P-H of 12 CR parents (CIXCOC, the OGAG* family ...) - counted as
            # unbonded, and enforce_single_molecule deleted the cap.
            if other in ("P", "S"):
                return dist < 1.6
            return dist < 1.2
        if s1_str in self.LARGE_NON_METALS or s2_str in self.LARGE_NON_METALS:
            return dist < 2.2
        return dist < 1.8

    def _drop_caps_on_saturated_n(self, species, coords, capped_h_indices, label=""):
        """MOF: a nitrogen with three non-metal partners takes no cap.

        An amine donor that loses its metal bond is already a neutral,
        closed-shell amine. Every capping path capped the cut anyway - the
        DABCO N of AMILUE, the N(CH2PO3)3 of ELIYUU, FOXHAE, FULWAN, RUFRIV,
        YASLOW - giving HN(C)3, an ammonium that is odd-electron when written
        neutral. The same holds whenever the three partners include H
        (secondary and primary amine donors), so partners are counted, not
        heavy atoms. Metals do not count. Caps on the nitrogen beyond three
        partners are removed, most crowded first; the parity repair that
        follows settles the electron count.

        Excluded: carbon (a fourth H on a three-coordinate C is a real sp3
        C-H) and P/S (phosphonium/sulfonium caps are a separate open question). Imidazolate, pyrazolate and pyridine N have two partners and are
        unaffected.
        """
        caps = [h for h in capped_h_indices if 0 <= h < len(species) and species[h] == "H"]
        if not caps:
            return species, coords, capped_h_indices
        pos = np.array(coords, dtype=float)

        def dist(i, j):
            return float(np.linalg.norm(pos[i] - pos[j]))

        caps_on = {}
        for h in caps:
            parent, best = None, float("inf")
            for j, sp in enumerate(species):
                if sp == "H" or sp in self.METALS:
                    continue
                d = dist(h, j)
                if self.is_valid_bond("H", sp, d) and d < best:
                    parent, best = j, d
            if parent is not None and species[parent] == "N":
                caps_on.setdefault(parent, []).append(h)

        drop = set()
        for n_idx, n_caps in sorted(caps_on.items()):
            partners = [
                j for j, sp in enumerate(species)
                if j != n_idx and sp not in self.METALS
                and self.is_valid_bond("N", sp, dist(n_idx, j))
            ]
            excess = len(partners) - 3
            if excess <= 0:
                continue

            def crowding(h):
                return min((dist(h, j) for j in range(len(species)) if j not in (h, n_idx)),
                           default=float("inf"))

            ranked = sorted(n_caps, key=lambda h: (round(crowding(h), 3), h))
            drop.update(ranked[:min(excess, len(ranked))])

        if not drop:
            return species, coords, capped_h_indices
        keep = [i for i in range(len(species)) if i not in drop]
        remap = {old: new for new, old in enumerate(keep)}
        print(f"  -> MOF caps: removed {len(drop)} capping H from saturated amine N "
              f"in '{label}'.")
        return ([species[i] for i in keep], [coords[i] for i in keep],
                [remap[h] for h in capped_h_indices if h in remap])

    # ------------------------------------------------------------------
    # One acid H per carboxylate
    # ------------------------------------------------------------------
    def _skip_saturated_h_cap(self, idx, species, coords):
        """MOF: never cap a complete sp atom. Before this, the aromatic
        edge rule in `_cap_open_oxygens` (two C/N partners, no H) capped
        alkyne carbons, so C#C came out as CH=CH."""
        return self._is_complete_sp_atom(idx, species, coords)

    def _carboxylate_sibling(self, i, species, coords):
        """The other O of the carboxyl group O `i` belongs to, or None.

        A carboxyl group here is a C bonded to exactly two O, each bonded to
        no other heavy non-metal atom (H and metals do not count). Excluded:
        carbonate/orthoester C (three or more O), esters and anhydrides (an O
        with a second heavy partner), and P/S oxoacids, where two or more O-H
        on one centre are a real closed-shell acid.
        """
        if species[i] != "O":
            return None
        pos = np.asarray(coords, dtype=float)

        def heavy_nbs(k):
            return [j for j, sj in enumerate(species)
                    if j != k and sj != "H" and sj not in self.METALS
                    and self.is_valid_bond(species[k], sj, float(np.linalg.norm(pos[k] - pos[j])))]

        nb = heavy_nbs(i)
        if len(nb) != 1 or species[nb[0]] != "C":
            return None
        c = nb[0]
        oxy = [j for j in heavy_nbs(c) if species[j] == "O"]
        if len(oxy) != 2 or i not in oxy:
            return None
        sib = oxy[0] if oxy[1] == i else oxy[1]
        if heavy_nbs(sib) != [c]:
            return None
        return sib

    def _carboxylate_cap_rank(self, o, species, coords):
        """Which O of a carboxylate takes the acid H: smaller is preferred.

        1. an O not bonded to a metal kept in the fragment: the metal-bound O
           stays the donor (M-O-C(=O)-OH... rather than M-O(H)-C);
        2. the longer C-O bond (C-OH ~1.31 A vs C=O ~1.21 A where the parent
           resolves it), compared at 0.01 A so noise does not decide;
        3. the lower atom index.
        """
        pos = np.asarray(coords, dtype=float)
        bound = any(sj in self.METALS and self.is_valid_bond("O", sj, float(np.linalg.norm(pos[o] - pos[j])))
                    for j, sj in enumerate(species))
        c_len = max((float(np.linalg.norm(pos[o] - pos[j])) for j, sj in enumerate(species)
                     if sj == "C" and self.is_valid_bond("O", "C", float(np.linalg.norm(pos[o] - pos[j])))),
                    default=0.0)
        return (1 if bound else 0, -round(c_len, 2), o)

    def _carboxylate_cap_veto(self, i, species, coords, pending=None):
        """MOF: a carboxylate that lost metals on both O takes ONE H.

        Every MOF capping site capped each O that lost a metal, so a
        carboxylate cut on both sides became R-C(OH)2, which has no
        closed-shell structure (the charge balance then
        removed one H by its own tie order).

        Skip O `i` when its sibling already carries an H, or when the sibling
        will be capped too and ranks first (_carboxylate_cap_rank).
        `pending` is the set of O the caller is about to cap; None means
        "any H-free sibling will be capped", which holds for
        _cap_open_oxygens, where every terminal O without H is capped.
        """
        sib = self._carboxylate_sibling(i, species, coords)
        if sib is None:
            return False
        pos = np.asarray(coords, dtype=float)
        if any(sj == "H" and float(np.linalg.norm(pos[sib] - pos[j])) < 1.2
               for j, sj in enumerate(species)):
            return True
        if pending is not None and sib not in pending:
            return False
        return (self._carboxylate_cap_rank(sib, species, coords)
                < self._carboxylate_cap_rank(i, species, coords))

    # ------------------------------------------------------------------
    # Formal-charge balance
    # ------------------------------------------------------------------
    # Metals with one common oxidation state in MOFs. The others are read from
    # the parent (see _metal_oxidation_states).
    _OX_FIXED = {"Zn": 2, "Mg": 2, "Ni": 2, "Al": 3, "Zr": 4, "Ti": 4}
    _OX_ALLOWED = {"Cu": (1, 2), "Co": (2, 3), "Mn": (2, 3, 4), "Fe": (2, 3),
                   "Cr": (2, 3), "V": (3, 4)}

    def _nonmetal_graph(self, species, coords):
        """Bond graph of the non-metal atoms (is_valid_bond), plus the set of
        non-metal atoms bonded to a metal in the same fragment."""
        pos = np.asarray(coords, dtype=float)
        n = len(species)
        adj = {i: [] for i in range(n) if species[i] not in self.METALS}
        bound = set()
        if n < 2:
            return adj, bound
        D = np.linalg.norm(pos[:, None, :] - pos[None, :, :], axis=-1)
        for i, j in zip(*np.where(np.triu(D < 2.7, 1))):
            i, j = int(i), int(j)
            mi, mj = species[i] in self.METALS, species[j] in self.METALS
            if mi and mj:
                continue
            if not self.is_valid_bond(species[i], species[j], float(D[i, j])):
                continue
            if mi or mj:
                bound.add(j if mi else i)
            else:
                adj[i].append(j)
                adj[j].append(i)
        return adj, bound

    @staticmethod
    def _aryl_oxide_bonds(species, coords, adj):
        pos = np.asarray(coords, dtype=float)
        return _fc_aryl_oxide_bonds(
            species, adj, lambda a, b: float(np.linalg.norm(pos[a] - pos[b])))

    def _metal_oxidation_states(self, metals_present):
        """{metal: oxidation state} for the metals of this structure, or None.

        Zn, Mg, Ni, Al, Zr and Ti take their one common state. A metal with
        several (Cu, Co, Mn, Fe, Cr, V) is read from the parent: the parent
        cell is neutral, so its metals carry minus the formal charge of its
        organic molecules. That works when the redox metal is the only one
        whose state is open and the result is a whole, allowed state; a mixed-
        valence or H-deficient parent gives None, and so does any metal
        outside both tables.
        """
        open_metals = sorted(m for m in metals_present if m not in self._OX_FIXED)
        ox = {m: self._OX_FIXED[m] for m in metals_present if m in self._OX_FIXED}
        if not open_metals:
            return ox
        if len(open_metals) > 1 or open_metals[0] not in self._OX_ALLOWED:
            return None
        cache = getattr(self, "_parent_ox_cache", None)
        struct = getattr(self, "structure", None)
        if cache is not None and cache[0] is struct:
            inferred = cache[1]
        else:
            inferred = self._infer_parent_metal_state(struct, open_metals[0])
            self._parent_ox_cache = (struct, inferred)
        if inferred is None:
            return None
        ox[open_metals[0]] = inferred
        return ox

    def _parent_organic_charge(self, struct):
        """Formal charge of all non-metal molecules of the periodic parent, or
        None when one has no closed-shell structure. Cached per structure."""
        cache = getattr(self, "_parent_qorg_cache", None)
        if cache is not None and cache[0] is struct:
            return cache[1]
        q_org = None
        try:
            species = [s.species_string for s in struct]
            adj = {i: set() for i, s in enumerate(species) if s not in self.METALS}
            length = {}
            centers, points, _images, dists = struct.get_neighbor_list(2.3)
            for i, j, d in zip(centers, points, dists):
                i, j = int(i), int(j)
                if i == j or i not in adj or j not in adj:
                    continue
                if self.is_valid_bond(species[i], species[j], float(d)):
                    adj[i].add(j)
                    adj[j].add(i)
                    k = frozenset((i, j))
                    length[k] = min(float(d), length.get(k, float("inf")))
            adj = {i: sorted(v) for i, v in adj.items()}
            single = _fc_aryl_oxide_bonds(
                species, adj, lambda a, b: length[frozenset((a, b))])
            q_org = 0
            for comp in _fc_components(adj):
                res = _fc_molecule(species, comp, adj, forbid=single)
                if res is None or res[1]:
                    q_org = None
                    break
                q_org += res[0]
        except Exception:
            q_org = None
        self._parent_qorg_cache = (struct, q_org)
        return q_org

    def parent_formal_charge(self):
        """Net formal charge of the parent cell (metals + organic molecules).

        Nonzero when the CIF is not charge-balanced as deposited: counter-ions
        stripped from an ionic framework, or H missing. None when it cannot be
        judged (an organic molecule without a closed-shell structure, a metal
        outside the tables, or a redox metal whose state cannot be inferred).
        A parent whose only open metal state was inferred is 0 by
        construction. Recorded on every MOF fragment of such a parent
        (parent_charge=), because its fragments were neutralised by caps
        rather than by the parent's own protons.
        """
        struct = getattr(self, "structure", None)
        if struct is None:
            return None
        species = [s.species_string for s in struct]
        ox = self._metal_oxidation_states({s for s in species if s in self.METALS})
        q_org = self._parent_organic_charge(struct)
        if ox is None or q_org is None:
            return None
        return sum(ox[s] for s in species if s in self.METALS) + q_org

    def _infer_parent_metal_state(self, struct, metal):
        if struct is None:
            return None
        try:
            species = [s.species_string for s in struct]
            q_org = self._parent_organic_charge(struct)
            if q_org is None:
                return None
            n_open = sum(1 for s in species if s == metal)
            q_fixed = sum(self._OX_FIXED[s] for s in species
                          if s in self.METALS and s != metal and s in self._OX_FIXED)
            if n_open == 0 or (-q_org - q_fixed) % n_open:
                return None
            state = (-q_org - q_fixed) // n_open
            return state if state in self._OX_ALLOWED[metal] else None
        except Exception:
            return None

    def formal_charge_of(self, species, coords):
        """Closed-shell formal charge of a fragment: metal oxidation states
        plus each non-metal molecule's charge. None when it cannot be judged
        (unknown metal state, or a molecule with no closed-shell structure)."""
        ox = self._metal_oxidation_states({s for s in species if s in self.METALS})
        if ox is None:
            return None
        adj, _ = self._nonmetal_graph(species, coords)
        single = self._aryl_oxide_bonds(species, coords, adj)
        total = sum(ox[s] for s in species if s in self.METALS)
        for comp in _fc_components(adj):
            res = _fc_molecule(species, comp, adj, forbid=single)
            if res is None or res[1]:
                return None
            total += res[0]
        return total

    def _balance_formal_charge(self, species, coords, capped_h_indices, label=""):
        """MOF: make the fragment's formal charge zero by removing or adding
        capping H. Returns (species, coords, capped_h, balanced).

        Every metal a ligand loses is capped with one H, whatever charge that
        ligand donated: CALF-20's triazolate N each took an H and left three
        triazolium, so C8H13N9O4Zn sat at +4 while tagged charge=0, and a
        carboxylate that lost metals from both O became C(OH)2, which has no
        closed-shell structure at all.

        Greedy, one H at a time. Each step takes the move that most improves
        (implausible charges, |net charge|, charged atoms). Ties go to a move
        on a molecule still bound to a metal (removal) or bound to none
        (addition), then O before N before S/P, then an O of a carboxylate
        whose other O is metal-bound (removed first, protonated last),
        then the atom farthest from any metal, then the lowest index. Moves:
          - remove a capping H from N/O/S/P/Se (never a parent atom, never C);
          - add an H to an N/O/S of a net-negative molecule, on an atom bonded
            to no metal and carrying no H, placed and validated as the parity
            repair does.
        Success is net 0 with no implausible charge; the fragment is then
        closed-shell whenever its metals are (Zn(II) d10), so the parity repair
        must not move an H again. Anything short of that returns the input
        unchanged and the writer quarantines the frame (charge).
        """
        metals_present = {s for s in species if s in self.METALS}
        ox = self._metal_oxidation_states(metals_present)
        if ox is None:
            return species, coords, capped_h_indices, False
        q_metal = sum(ox[s] for s in species if s in self.METALS)
        sp = list(species)
        co = [np.array(c, dtype=float) for c in coords]
        caps = {h for h in capped_h_indices if 0 <= h < len(sp) and sp[h] == "H"}
        adj, bound = self._nonmetal_graph(sp, co)
        # Heavy atoms never move here and only H come and go, so one set serves
        # every step.
        single = self._aryl_oxide_bonds(sp, co, adj)
        cache = {}
        removed, added = set(), []
        metal_pos = [co[i] for i in range(len(sp)) if sp[i] in self.METALS]

        def evaluate(sp_, adj_):
            tot_q, bad, chg = q_metal, 0, 0
            comp_of, comp_q, charges = {}, {}, {}
            for comp in _fc_components(adj_):
                res = _fc_molecule(sp_, comp, adj_, cache, single)
                if res is None:
                    return None
                tot_q, bad, chg = tot_q + res[0], bad + res[1], chg + res[2]
                charges.update(res[3])
                for i in comp:
                    comp_of[i] = comp
                    comp_q[i] = res[0]
            return (bad, abs(tot_q), chg), tot_q, charges, comp_of, comp_q

        def metal_dist(p):
            if not metal_pos:
                return 0.0
            return round(min(float(np.linalg.norm(p - m)) for m in metal_pos), 3)

        def coordinated_carboxyl(o):
            # O of a carboxylate whose other O is bound to a metal in the
            # fragment. Its H goes first and it is protonated last, so
            # the group stays M-O2C-R and the acid H sits on a free end:
            # Zn-O2C-C6H4-COOH, not Zn<-O=C(OH)-C6H4-COO-, which "farthest
            # from any metal" alone gave in 73 Zn frames.
            sib = self._carboxylate_sibling(o, sp, co)
            return sib is not None and sib in bound

        rank = {"O": 0, "N": 1}
        max_h = {"O": 1, "S": 1, "N": 2}
        for _step in range(2 * len(caps) + 50):
            cur = evaluate(sp, adj)
            if cur is None:
                break
            key, tot_q, charges, comp_of, comp_q = cur
            if key[0] == 0 and tot_q == 0:
                break
            options = []
            for h in sorted(caps):
                if len(adj.get(h, [])) != 1:
                    continue
                p = adj[h][0]
                if sp[p] not in ("N", "O", "S", "P", "Se"):
                    continue
                trial = {i: [j for j in v if j != h] for i, v in adj.items() if i != h}
                res = evaluate(sp, trial)
                if res is None:
                    continue
                on_metal = any(i in bound for i in comp_of[p])
                options.append((res[0], 0 if on_metal else 1, rank.get(sp[p], 2),
                                0 if coordinated_carboxyl(p) else 1,
                                -metal_dist(co[h]), h, ("remove", h, trial)))
            if tot_q < 0 or key[0]:
                ghost = len(sp)
                for a in sorted(charges):
                    if comp_q[a] >= 0 or a in bound or sp[a] not in max_h:
                        continue
                    if len(adj[a]) > max_h[sp[a]] or any(sp[j] == "H" for j in adj[a]):
                        continue
                    # Never make R-C(OH)2: with conjugation it reads as
                    # a closed-shell quinoid, so the charge alone would accept it.
                    sib = self._carboxylate_sibling(a, sp, co)
                    if sib is not None and any(sp[j] == "H" for j in adj.get(sib, [])):
                        continue
                    trial = {i: list(v) for i, v in adj.items()}
                    trial[a] = trial[a] + [ghost]
                    trial[ghost] = [a]
                    res = evaluate(sp + ["H"], trial)
                    if res is None:
                        continue
                    on_metal = any(i in bound for i in comp_of[a])
                    options.append((res[0], 1 if on_metal else 0, rank.get(sp[a], 2),
                                    1 if coordinated_carboxyl(a) else 0,
                                    -metal_dist(co[a]), a, ("add", a, None)))
            better = sorted((o for o in options if o[0] < key), key=lambda o: o[:6])
            moved = False
            for o in better:
                kind, idx, trial = o[6]
                if kind == "remove":
                    adj = trial
                    caps.discard(idx)
                    removed.add(idx)
                    moved = True
                    break
                new_h = self._place_balance_h(idx, sp, co, adj, removed, caps)
                if new_h is None:
                    continue
                adj[idx].append(new_h)
                adj[new_h] = [idx]
                caps.add(new_h)
                added.append(new_h)
                moved = True
                break
            if not moved:
                break

        final = evaluate(sp, adj)
        if final is None or final[0][0] or final[1] != 0:
            q = None if final is None else final[1]
            print(f"  -> MOF charge: could not reach a neutral closed-shell structure "
                  f"for '{label}' (formal charge {q}); left for quarantine.")
            return species, coords, capped_h_indices, False
        if not removed and not added:
            return species, coords, capped_h_indices, True
        keep = [i for i in range(len(sp)) if i not in removed]
        new_index = {old: k for k, old in enumerate(keep)}
        out_sp = [sp[i] for i in keep]
        out_co = [co[i] for i in keep]
        out_caps = sorted(new_index[h] for h in caps)
        new_added = sorted(new_index[h] for h in added if h in new_index)
        if new_added:
            self.optimize_capped_h_geometry_only(out_sp, out_co, new_added)
        print(f"  -> MOF charge: removed {len(removed)} and added {len(added)} "
              f"capping H to make '{label}' neutral.")
        return out_sp, out_co, out_caps, True

    _KEEP_SINGLE_ATOM_BRIDGES = True
    # The in-plane splay of _clear_sp2_cap stops at the same angle.
    _SP2_PLANE_MAX_TILT = 20.0

    # An O-H cap needs this much room (A) to every atom it is not bonded to;
    # the balancer asks the same of an H it adds.
    _MIN_OH_CAP_GAP = 1.5

    def _fix_terminal_cap_geometry(self, species, coords, capped_h_indices):
        # The balancer may yet remove the H in the way, so nothing leaves its
        # plane here; fix_odd_electron_multiplicity runs the full search.
        self._separate_capped_oh(species, coords, capped_h_indices, in_plane_only=True)

    def fix_odd_electron_multiplicity(self, species, coords, capped_h_indices, label):
        """The shared parity and charge step, the last one that adds or removes
        H, and then the final O-H directions."""
        species, coords, capped_h_indices = super().fix_odd_electron_multiplicity(
            species, coords, capped_h_indices, label)
        self._separate_capped_oh(species, coords, capped_h_indices)
        return species, coords, capped_h_indices

    def _separate_capped_oh(self, species, coords, capped_h_indices, in_plane_only=False):
        """Turn capped O-H about their C-O (X-O) bond where one is closer than
        _MIN_OH_CAP_GAP to an atom it is not bonded to. Moves caps in place.

        enforce_capped_oh_geometry gives each O-H one of two in-plane
        positions with all other H fixed, so a COOH beside a phenol O-H can
        find both taken although the phenol H has room on its other side.
        Here an O-H and the capped O-H it touches are chosen together:
        in-plane positions first, turning as few as possible, and steps of 30
        degrees only when no in-plane choice is free. Without a free choice the
        roomiest one is kept. O-H length and angle do not change. Not covered:
        caps on C and N, whose direction is fixed by their own neighbours."""
        n = len(species)
        pos = np.array([np.asarray(c, dtype=float) for c in coords])
        rotors = {}
        for h in capped_h_indices or []:
            if not (0 <= h < n) or species[h] != "H":
                continue
            d = np.linalg.norm(pos - pos[h], axis=1)
            o = min((i for i in range(n) if species[i] == "O"),
                    key=lambda i: d[i], default=None)
            if o is None or not self.is_valid_bond("O", "H", float(d[o])):
                continue
            od = np.linalg.norm(pos - pos[o], axis=1)
            axis = [i for i in range(n) if i != o and species[i] != "H"
                    and species[i] not in self.METALS
                    and self.is_valid_bond("O", species[i], float(od[i]))]
            if len(axis) == 1:
                rotors[h] = (o, axis[0])

        def gaps(h, p, where):
            d = np.linalg.norm(where - p, axis=1)
            d[[h, rotors[h][0]]] = np.inf
            return d

        def turned(h, degrees):
            o, a = rotors[h]
            k = (pos[o] - pos[a]) / np.linalg.norm(pos[o] - pos[a])
            v = pos[h] - pos[o]
            r = np.deg2rad(degrees)
            return pos[o] + (v * np.cos(r) + np.cross(k, v) * np.sin(r)
                             + k * np.dot(k, v) * (1.0 - np.cos(r)))

        def best_choice(group, angles):
            """((free, -turned, gap), positions) of the best combination."""
            options = {h: [(a, turned(h, a) if a else pos[h]) for a in angles]
                       for h in group}
            best = None
            for combo in itertools.product(*(options[h] for h in group)):
                where = pos.copy()
                for h, (_a, p) in zip(group, combo):
                    where[h] = p
                gap = round(min(float(gaps(h, where[h], where).min()) for h in group), 3)
                free = gap >= self._MIN_OH_CAP_GAP
                n_turned = sum(1 for a, _p in combo if a)
                key = (free, -n_turned if free else 0, gap)
                if best is None or key > best[0]:
                    best = (key, where)
            return best

        for h in sorted(rotors):
            d = gaps(h, pos[h], pos)
            if round(float(d.min()), 3) >= self._MIN_OH_CAP_GAP:
                continue
            # The capped O-H it may collide with in either position, nearest
            # first; three rotors keep the 30 degree search small.
            reach = {k: min(float(np.linalg.norm(pos[k] - p)) for p in (pos[h], turned(h, 180)))
                     for k in rotors if k != h}
            near = sorted((k for k in reach if reach[k] < self._MIN_OH_CAP_GAP),
                          key=lambda k: (round(reach[k], 3), k))
            group = [h] + near[:2]
            before = round(min(float(gaps(k, pos[k], pos).min()) for k in group), 3)
            choice = best_choice(group, (0, 180))
            if not choice[0][0] and not in_plane_only:
                choice = max(choice, best_choice(group, range(0, 360, 30)),
                             key=lambda c: c[0])
            if choice[0][2] > before:
                pos = choice[1]
        for h in rotors:
            if not np.array_equal(pos[h], np.asarray(coords[h], dtype=float)):
                coords[h] = pos[h].copy()

    def _place_balance_h(self, a, species, coords, adj, ignore=(), caps=()):
        """Put one H on atom a, pointing away from its heavy neighbours, with
        one bonded contact and >= 1.5 A to everything else. Where another
        capped O-H (`caps`) takes the room of an O-H, that one is turned.
        Returns the index of the new H or None."""
        pos = np.asarray(coords[a], dtype=float)
        nbs = [j for j in adj[a] if species[j] != "H"]
        if nbs:
            vec = np.mean([pos - np.asarray(coords[j], dtype=float) for j in nbs], axis=0)
        else:
            vec = np.array([0.0, 0.0, 1.0])
        if np.linalg.norm(vec) < 1e-9:
            vec = np.array([0.0, 0.0, 1.0])
        bl = self.cap_bond_length(species[a])
        before = len(species)
        for mhh in (1.5, 1.2):
            self.place_capping_h(a, vec, bl, species, coords, min_hh=mhh, capped_h_flags=None)
            if len(species) > before:
                break
        if len(species) == before:
            return self._place_oh_turning_caps(a, vec, bl, species, coords, ignore, caps)
        new = len(species) - 1
        npos = np.asarray(coords[new], dtype=float)
        contacts = sum(1 for j in range(new) if j not in ignore
                       and self.is_valid_bond(species[j], "H",
                                             float(np.linalg.norm(np.asarray(coords[j], dtype=float) - npos))))
        nearest = min((float(np.linalg.norm(np.asarray(coords[j], dtype=float) - npos))
                       for j in range(new) if j != a and j not in ignore),
                      default=float("inf"))
        if contacts != 1 or nearest < 1.5:
            species.pop()
            coords.pop()
            return self._place_oh_turning_caps(a, vec, bl, species, coords, ignore, caps)
        coords[new] = npos
        return new

    def _place_oh_turning_caps(self, a, vec, bl, species, coords, ignore, caps):
        """Fallback of _place_balance_h for an O: add its H and choose the
        position together with the capped O-H around it. Nothing changes and
        None is returned when the new H still has no room."""
        if species[a] != "O":
            return None
        keep = [i for i in range(len(species)) if i not in ignore]
        index = {old: k for k, old in enumerate(keep)}
        sp = [species[i] for i in keep] + ["H"]
        co = [np.asarray(coords[i], dtype=float) for i in keep]
        co.append(co[index[a]] + bl * vec / np.linalg.norm(vec))
        new = len(sp) - 1
        self.enforce_capped_oh_geometry(sp, co, [new])
        turnable = [index[h] for h in caps if h in index]
        self._separate_capped_oh(sp, co, turnable + [new])
        d = np.linalg.norm(np.array(co) - co[new], axis=1)
        d[[new, index[a]]] = np.inf
        if round(float(d.min()), 3) < self._MIN_OH_CAP_GAP:
            return None
        for old, k in index.items():
            if k in turnable:
                coords[old] = co[k]
        species.append("H")
        coords.append(co[new])
        return len(species) - 1

    # ------------------------------------------------------------------
    # Parent pre-scan (MOF)
    # ------------------------------------------------------------------
    # Same idea as the COF pre-scan, different rules. Thresholds measured over
    # the 5226-structure cr_cifs_noduplicated collection; the COF numbers do
    # NOT transfer, and three of them would be actively wrong here:
    #
    #  * the neutral-organic valence table flags ordinary oxoanion chemistry.
    #    Sulfonate S, phosphonate P, perchlorate Cl and quaternary N were 193
    #    "defects" in a 396-structure pilot, 11.9% of it. Using each element's
    #    MAXIMUM common valence drops that to 1.0%.
    #  * "peroxide O-O" is meaningless with this bond model: the O-O contacts
    #    run to 1.79 A, which is just the generic `dist < 1.8` rule firing.
    #    Only a genuinely overlapping pair (< 1.20 A) means anything.
    #  * an isolated ATOM is normal in a MOF. Across the collection those are
    #    598 O, 222 Cl, 191 I, 54 Br, 40 F - halide counter-ions and water
    #    oxygens whose hydrogens the refinement never located. Rejecting them
    #    would throw away 238 sound structures, so only an isolated HYDROGEN
    #    counts, which is the same defect the COF rule catches.
    #
    # Metals are exempt from every coordination test, and never counted toward
    # a ligand's valence: a bridging mu-O carries two metals plus its carbon
    # and is perfectly ordinary. Metals are identified from the periodic table,
    # NOT from self.METALS, so a structure is never blamed for containing an
    # element this fragmenter happens not to support (Cd, Eu, Ag, Tb, Gd, In,
    # La, U and others are 39.7% of the collection and fail later with "No
    # metal found" - a capability gap, not a broken parent).
    _MOF_PRESCAN_MIN_NONBONDED = 0.90
    _MOF_PRESCAN_MAX_CC = 1.80
    _MOF_PRESCAN_MAX_OO = 1.20
    # Maximum common valence, not the neutral-organic one.
    # P is 6, not 5: PF6- is a standard counter-ion and AFEJOK carries three
    # of them. S stays at 6 (sulfate); AFOYIE's sulfur with SEVEN oxygens at
    # 1.44-1.52 A is a genuine disorder artifact and is caught.
    _MOF_PRESCAN_VALENCE = {"H": 1, "B": 4, "C": 4, "N": 4, "O": 2, "F": 1,
                            "Si": 6, "P": 6, "S": 6, "Cl": 4, "Br": 4, "I": 4}

    @staticmethod
    def _is_metal_element(symbol):
        try:
            from pymatgen.core.periodic_table import Element
            el = Element(symbol)
            return bool(el.is_metal or el.is_metalloid
                        or el.is_lanthanoid or el.is_actinoid)
        except Exception:
            return False

    def prescan_parent(self, struct, max_report=6):
        """Return a list of (rule, detail) defects in a MOF parent structure."""
        struct = _merge_symmetry_duplicates(struct)
        sym = []
        for site in struct:
            try:
                sym.append(site.specie.symbol)
            except Exception:
                sym.append(max(site.species.items(), key=lambda kv: kv[1])[0].symbol)
        n = len(sym)
        if n == 0:
            return [("empty", "structure has no sites")]
        try:
            nbrs = struct.get_all_neighbors(3.2)
        except Exception as exc:                      # pragma: no cover
            return [("prescan-failed", f"neighbour search failed: {exc}")]

        metal = [self._is_metal_element(s) for s in sym]
        deg = [0] * n
        ligand_deg = [0] * n     # bonds to NON-metals only
        heavy_deg = [0] * n
        h_count = [0] * n
        close, stretched, overlap_oo = [], [], []

        for i in range(n):
            for nb in nbrs[i]:
                j = int(nb.index)
                if j < i:
                    continue
                d = float(nb.nn_distance)
                a, b = sym[i], sym[j]
                # Two hydrogens are never bonded to each other, and neither
                # are two fluorines: the only F-F bond is F2 gas, and ATAYEB's
                # "F-F at 1.657 A" is two CF3 fluorines that the generic
                # dist < 1.8 rule mistakes for a bond, which then made each F
                # look two-coordinate. MOFFragmenter.is_valid_bond still says
                # otherwise and is deliberately left alone, so the exception is
                # made here. Other halogen pairs are NOT excluded - triiodide
                # is a real counter-ion.
                _phantom = (a == b) and a in ("H", "F")
                bonded = not _phantom and self.is_valid_bond(a, b, d)
                if bonded:
                    deg[i] += 1
                    deg[j] += 1
                    if not metal[j]:
                        ligand_deg[i] += 1
                    if not metal[i]:
                        ligand_deg[j] += 1
                    if b == "H":
                        h_count[i] += 1
                    else:
                        heavy_deg[i] += 1
                    if a == "H":
                        h_count[j] += 1
                    else:
                        heavy_deg[j] += 1
                    if a == "C" and b == "C" and d > self._MOF_PRESCAN_MAX_CC:
                        stretched.append((i, j, d))
                    elif a == "O" and b == "O" and d < self._MOF_PRESCAN_MAX_OO:
                        overlap_oo.append((i, j, d))
                elif d < self._MOF_PRESCAN_MIN_NONBONDED:
                    close.append((i, j, d))

        over = [
            (i, sym[i], ligand_deg[i]) for i in range(n)
            if not metal[i]
            and sym[i] in self._MOF_PRESCAN_VALENCE
            and ligand_deg[i] > self._MOF_PRESCAN_VALENCE[sym[i]]
        ]
        lone_h = [i for i in range(n) if sym[i] == "H" and deg[i] == 0]
        bare_c = [
            i for i in range(n)
            if sym[i] == "C" and not metal[i]
            and heavy_deg[i] <= 1 and h_count[i] == 0
        ]

        def _pairs(items):
            return ", ".join(f"{sym[i]}{i}-{sym[j]}{j} {d:.3f}A"
                             for i, j, d in items[:max_report]) + (
                f" (+{len(items) - max_report} more)" if len(items) > max_report else "")

        def _atoms(items):
            return ", ".join(str(x) for x in items[:max_report]) + (
                f" (+{len(items) - max_report} more)" if len(items) > max_report else "")

        violations = []
        if close:
            violations.append(("close-contact",
                               f"{len(close)} non-bonded pair(s) under "
                               f"{self._MOF_PRESCAN_MIN_NONBONDED:.2f} A: {_pairs(close)}"))
        if over:
            violations.append(("over-coordinated",
                               f"{len(over)} ligand atom(s) beyond max valence: "
                               + _atoms([f"{e}{i} has {d} non-metal bonds" for i, e, d in over])))
        if lone_h:
            violations.append(("isolated-hydrogen",
                               f"{len(lone_h)} hydrogen(s) with no bond: "
                               + _atoms([f"H{i}" for i in lone_h])))
        if bare_c:
            violations.append(("bare-carbon",
                               f"{len(bare_c)} carbon(s) with <=1 heavy neighbour and no H: "
                               + _atoms([f"C{i}" for i in bare_c])))
        if overlap_oo:
            violations.append(("overlapping-oxygens",
                               f"{len(overlap_oo)} O-O pair(s) under "
                               f"{self._MOF_PRESCAN_MAX_OO:.2f} A: {_pairs(overlap_oo)}"))
        if stretched:
            violations.append(("stretched-CC",
                               f"{len(stretched)} C-C bond(s) over "
                               f"{self._MOF_PRESCAN_MAX_CC:.2f} A: {_pairs(stretched)}"))
        return violations

    @staticmethod
    def _safe_name(text):
        safe = []
        for ch in str(text):
            safe.append(ch if ch.isalnum() or ch in {"-", "_"} else "_")
        return "".join(safe).strip("_") or "fragment"

    @staticmethod
    def _species_coords_unique_key(species, coords, decimals=3):
        species = [str(sp) for sp in species]
        coords = [np.array(c, dtype=float) for c in coords]
        counts = tuple(sorted((sp, species.count(sp)) for sp in set(species)))
        if len(coords) <= 1:
            return counts, ()

        distances = []
        for i in range(len(coords)):
            for j in range(i + 1, len(coords)):
                pair = tuple(sorted((species[i], species[j])))
                d = round(float(np.linalg.norm(coords[i] - coords[j])), decimals)
                distances.append((pair[0], pair[1], d))
        return counts, tuple(sorted(distances))

    @classmethod
    def _molecule_unique_key(cls, mol, decimals=3):
        return cls._species_coords_unique_key(mol.species, mol.cart_coords, decimals=decimals)

    @classmethod
    def _xyz_unique_key(cls, path, decimals=3):
        species = []
        coords = []
        for line in Path(path).read_text().splitlines()[2:]:
            parts = line.split()
            if len(parts) < 4:
                continue
            species.append(parts[0])
            coords.append(np.array([float(x) for x in parts[1:4]], dtype=float))
        if not species:
            return None
        return cls._chemical_identity_key(species, coords, decimals=decimals)



    def _append_merged_atoms(self, species, coords, add_species, add_coords, tol=0.08):
        for sp, coord in zip(add_species, add_coords):
            c = np.array(coord, dtype=float)
            duplicate = False
            for i, old_sp in enumerate(species):
                if old_sp != sp:
                    continue
                if np.linalg.norm(np.array(coords[i], dtype=float) - c) <= tol:
                    duplicate = True
                    break
            if not duplicate:
                species.append(sp)
                coords.append(c)

    def _cap_path_j_open_oxygens(self, species, coords, capped_h_flags):
        heavy_idx = [i for i, sp in enumerate(species) if sp != "H"]
        capped_central_atoms = set()

        for i in list(heavy_idx):
            if i >= len(species) or species[i] != "O":
                continue
            if self.oxygen_already_protonated(i, species, coords):
                opos = np.array(coords[i], dtype=float)
                for j in heavy_idx:
                    if i == j: continue
                    d = np.linalg.norm(opos - np.array(coords[j], dtype=float))
                    if self.is_valid_bond("O", species[j], d):
                        if species[j] in ("C", "P", "S"):
                            capped_central_atoms.add(j)

        for i in list(heavy_idx):
            if i >= len(species) or species[i] != "O":
                continue
            if self.oxygen_already_protonated(i, species, coords):
                continue
            opos = np.array(coords[i], dtype=float)
            heavy_neighbors = []
            has_metal = False
            for j, spj in enumerate(species):
                if i == j or spj == "H":
                    continue
                d = np.linalg.norm(opos - np.array(coords[j], dtype=float))
                if self.is_valid_bond("O", spj, d):
                    heavy_neighbors.append(j)
                    if spj in self.METALS:
                        has_metal = True
            # Open carboxylate/terminal oxygens from helper linkers have only
            # the carbonyl/carboxyl carbon left after the missing node was cut.
            if has_metal or len(heavy_neighbors) != 1 or species[heavy_neighbors[0]] not in ("C", "P", "S"):
                continue

            central_idx = heavy_neighbors[0]
            if central_idx in capped_central_atoms:
                continue

            base = opos - np.array(coords[central_idx], dtype=float)
            cap_len = self.cap_bond_length("O")
            before = len(species)
            self.place_capping_h(i, base, cap_len, species, coords, min_hh=1.5, capped_h_flags=capped_h_flags)
            if len(species) == before and np.linalg.norm(base) > 1e-12:
                self.place_capping_h(i, -base, cap_len, species, coords, min_hh=1.5, capped_h_flags=capped_h_flags)

    def _recover_open_node_linkers_from_structure(self, struct, node_species, node_coords, species, coords, minimize=False):
        recovered = []
        if struct is None or not species:
            return recovered

        def current_heavy_neighbors(idx):
            out = []
            ci = np.array(coords[idx], dtype=float)
            for j, sp in enumerate(species):
                if j == idx or sp == "H":
                    continue
                d = np.linalg.norm(ci - np.array(coords[j], dtype=float))
                if self.is_valid_bond(species[idx], sp, d):
                    out.append(j)
            return out

        open_carbons = []
        for i, sp in enumerate(species):
            if sp != "C":
                continue
            nbs = current_heavy_neighbors(i)
            o_ct = sum(1 for nb in nbs if species[nb] == "O")
            c_ct = sum(1 for nb in nbs if species[nb] == "C")
            if o_ct >= 2 and c_ct == 0:
                open_carbons.append(i)
        if not open_carbons:
            return recovered

        lattice = np.array(struct.lattice.matrix, dtype=float)
        image_atoms = []
        for si, site in enumerate(struct):
            sp = site.species_string
            for ia in (-1, 0, 1):
                for ib in (-1, 0, 1):
                    for ic in (-1, 0, 1):
                        shift = ia * lattice[0] + ib * lattice[1] + ic * lattice[2]
                        image_atoms.append((sp, np.array(site.coords, dtype=float) + shift, si, (ia, ib, ic)))

        existing_heavy = [np.array(c, dtype=float) for sp, c in zip(species, coords) if sp != "H"]

        for cidx in open_carbons:
            target = np.array(coords[cidx], dtype=float)
            matches = [
                (np.linalg.norm(pos - target), ai)
                for ai, (sp, pos, _, _) in enumerate(image_atoms)
                if sp == "C" and np.linalg.norm(pos - target) <= 0.35
            ]
            if not matches:
                continue
            _, match_ai = min(matches, key=lambda x: x[0])
            match_pos = image_atoms[match_ai][1]

            local = []
            for ai, (sp, pos, si, img) in enumerate(image_atoms):
                if np.linalg.norm(pos - target) <= 35.0:
                    local.append((ai, sp, pos, si, img))
            local_ids = {ai: li for li, (ai, _, _, _, _) in enumerate(local)}
            match_li = local_ids.get(match_ai)
            if match_li is None:
                continue

            start_candidates = []
            for li, (ai, sp, pos, _, _) in enumerate(local):
                if li == match_li or sp != "C":
                    continue
                d = np.linalg.norm(pos - match_pos)
                if self.is_valid_bond("C", "C", d):
                    # Prefer the carbon that is not already present in the assembled fragment.
                    nearest_existing = min((np.linalg.norm(pos - old) for old in existing_heavy), default=float("inf"))
                    start_candidates.append((nearest_existing, d, li))
            start_candidates = [x for x in start_candidates if x[0] > 0.35]
            if not start_candidates:
                continue
            _, _, start_li = min(start_candidates, key=lambda x: (x[1], -x[0]))

            adj = {li: [] for li in range(len(local))}
            for a in range(len(local)):
                _, spa, posa, _, _ = local[a]
                if spa in self.METALS:
                    continue
                for b in range(a + 1, len(local)):
                    _, spb, posb, _, _ = local[b]
                    if spb in self.METALS:
                        continue
                    d = np.linalg.norm(posa - posb)
                    if self.is_valid_bond(spa, spb, d):
                        adj[a].append(b)
                        adj[b].append(a)

            q = deque([start_li, match_li])
            seen = {start_li, match_li}
            comp = []
            while q and len(comp) <= 120:
                u = q.popleft()
                comp.append(u)
                for v in adj.get(u, []):
                    if v not in seen:
                        seen.add(v)
                        q.append(v)
            if len(comp) > 120:
                continue

            comp_species = [local[li][1] for li in comp]
            comp_coords = [local[li][2] for li in comp]
            if minimize:
                psp, pco, pflags = self._first_connected_ring_fragment(comp_species, comp_coords, node_species, node_coords)
                if psp:
                    recovered.append((psp, pco, pflags))
            else:
                recovered.append((comp_species, comp_coords, [False] * len(comp_species)))
        return recovered

    def _path_j_second_node_family(self, stem):
        name = self._safe_name(stem).upper()
        return name.startswith("PCN-") or name.startswith("PCN_") or name.startswith("NU-") or name.startswith("NU_")

    def _one_node_paddlewheel_family(self, stem):
        name = self._safe_name(stem).upper()
        return name.startswith("CU-BTC") or name.startswith("DUT-49")

    def _export_moffragmentor_library(self, result, stem):
        # Always populate self.extracted_linkers
        linkers_coll = getattr(result, "linkers", [])
        sbus = getattr(linkers_coll, "sbus", list(linkers_coll) if linkers_coll is not None else [])
        for sbu in sbus:
            mol = getattr(sbu, "molecule", None)
            if mol is not None:
                sp = [str(x) for x in mol.species]
                co = [c for c in mol.cart_coords]
                orig_indices = getattr(sbu, "indices", None)
                sp, co = self._clean_linker_molecule(sp, co, orig_indices=orig_indices)
                if sp:
                    if not hasattr(self, "extracted_linkers"):
                        self.extracted_linkers = []
                    key = self._chemical_identity_key(sp, co)
                    if not any(self._chemical_identity_key(x[0], x[1]) == key for x in self.extracted_linkers):
                        self.extracted_linkers.append((sp, co))

        node_dir = Path("mof_nodes_lib")
        linker_dir = Path("mof_linkers_lib")
        node_dir.mkdir(exist_ok=True)
        linker_dir.mkdir(exist_ok=True)
        file_stem = self._safe_name(stem)

        for collection, out_dir, kind in ((getattr(result, "nodes", []), node_dir, "node"), (getattr(result, "linkers", []), linker_dir, "linker")):
            if any(out_dir.glob(f"{file_stem}_*.xyz")):
                continue

            existing_keys = set()
            for old in out_dir.glob("*.xyz"):
                try:
                    key = self._xyz_unique_key(old)
                except Exception:
                    key = None
                if key is not None:
                    existing_keys.add(key)

            sbus = getattr(collection, "sbus", list(collection) if collection is not None else [])
            candidates = []
            if kind == "node":
                _merge_cutoff = 3.5
                struct = result.structure
                _lat = struct.lattice.matrix
                
                node_list = []
                for sbu in sbus:
                    mol = getattr(sbu, "molecule", None)
                    if mol is not None:
                        node_list.append({
                            'species': [str(x) for x in mol.species],
                            'coords': [np.array(c, dtype=float) for c in mol.cart_coords]
                        })
                
                visited_indices = set()
                for i, n1 in enumerate(node_list):
                    if i in visited_indices:
                        continue
                    group_indices = {i}
                    group_sp = list(n1['species'])
                    group_co = list(n1['coords'])
                    
                    q_g = deque([i])
                    while q_g:
                        curr_idx = q_g.popleft()
                        curr_node = node_list[curr_idx]
                        curr_metals = [curr_node['coords'][k] for k in range(len(curr_node['species'])) if curr_node['species'][k] in self.METALS]
                        
                        for j, n2 in enumerate(node_list):
                            if j in visited_indices or j in group_indices:
                                continue
                            n2_sp = n2['species']
                            n2_co = n2['coords']
                            
                            should_merge = False
                            best_shift = np.zeros(3)
                            best_d = float("inf")
                            for ia in (-1, 0, 1):
                                for ib in (-1, 0, 1):
                                    for ic in (-1, 0, 1):
                                        shift = ia * _lat[0] + ib * _lat[1] + ic * _lat[2]
                                        for om_pos in [n2_co[k] + shift for k in range(len(n2_sp)) if n2_sp[k] in self.METALS]:
                                            for nm_pos in curr_metals:
                                                d = float(np.linalg.norm(om_pos - nm_pos))
                                                if 0.1 < d < _merge_cutoff and d < best_d:
                                                    should_merge = True
                                                    best_shift = shift
                                                    best_d = d
                            if should_merge:
                                for k in range(len(n2_sp)):
                                    group_sp.append(n2_sp[k])
                                    group_co.append(n2_co[k] + best_shift)
                                group_indices.add(j)
                                q_g.append(j)
                    visited_indices.update(group_indices)
                    final_sp = []
                    final_co = []
                    self._append_merged_atoms(final_sp, final_co, group_sp, group_co)
                    candidates.append((final_sp, final_co, None))
            else:
                for sbu in sbus:
                    mol = getattr(sbu, "molecule", None)
                    if mol is not None:
                        sp = [str(x) for x in mol.species]
                        co = [c for c in mol.cart_coords]
                        orig_indices = getattr(sbu, "indices", None)
                        candidates.append((sp, co, orig_indices))

            seen = set(existing_keys)
            out_idx = 0
            for sp, co, orig_indices in candidates:
                if kind == "linker":
                    sp, co = self._clean_linker_molecule(sp, co, orig_indices=orig_indices)
                    if not sp:
                        continue
                        
                key = self._chemical_identity_key(sp, co)
                if key in seen:
                    continue
                seen.add(key)
                
                out = out_dir / f"{file_stem}_{out_idx:02d}.xyz"
                while out.exists():
                    out_idx += 1
                    out = out_dir / f"{file_stem}_{out_idx:02d}.xyz"
                Molecule(sp, co).to(filename=str(out), fmt="xyz")
                out_idx += 1

    def _export_mof_component_library(self, species, coords, stem, kind, orig_indices=None):
        if kind == "linker":
            sp_clean, co_clean = self._clean_linker_molecule(species, coords, orig_indices=orig_indices)
            if sp_clean:
                if not hasattr(self, "extracted_linkers"):
                    self.extracted_linkers = []
                key = self._chemical_identity_key(sp_clean, co_clean)
                if not any(self._chemical_identity_key(x[0], x[1]) == key for x in self.extracted_linkers):
                    self.extracted_linkers.append((sp_clean, co_clean))

        out_dir = Path("mof_nodes_lib") if kind == "node" else Path("mof_linkers_lib")
        out_dir.mkdir(exist_ok=True)
        file_stem = self._safe_name(stem)

        if any(out_dir.glob(f"{file_stem}_*.xyz")):
            return False

        existing_keys = set()
        for old in out_dir.glob("*.xyz"):
            try:
                key = self._xyz_unique_key(old)
            except Exception:
                key = None
            if key is not None:
                existing_keys.add(key)

        if kind == "linker":
            species, coords = self._clean_linker_molecule(species, coords, orig_indices=orig_indices)
            if not species:
                return False

        key = self._chemical_identity_key(species, coords)
        if key in existing_keys:
            return False

        out_idx = 0
        out = out_dir / f"{file_stem}_{out_idx:02d}.xyz"
        while out.exists():
            out_idx += 1
            out = out_dir / f"{file_stem}_{out_idx:02d}.xyz"

        Molecule(species, coords).to(filename=str(out), fmt="xyz")
        return True

    def _fallback_export_mof_node_linker(self, mof_path):
        struct = self._load_clean_structure(mof_path)
        if struct is None:
            return False

        symbols = [str(site.species_string) for site in struct]
        neighs = struct.get_all_neighbors(r=3.6)
        graph = [[] for _ in range(len(struct))]
        for i, ns in enumerate(neighs):
            si = symbols[i]
            ci = struct[i].coords
            for n in ns:
                j = n.index
                if j <= i:
                    continue
                d = float(np.linalg.norm(ci - n.coords))
                
                is_bonded = False
                if si in self.METALS and symbols[j] in self.METALS:
                    if d < 3.6:
                        is_bonded = True
                else:
                    if self.is_valid_bond(si, symbols[j], d):
                        is_bonded = True
                        
                if is_bonded:
                    graph[i].append((j, n.coords - ci))
                    graph[j].append((i, ci - n.coords))

        metals = [i for i, s in enumerate(symbols) if s in self.METALS]
        if not metals:
            return False

        center = struct.lattice.get_cartesian_coords([0.5, 0.5, 0.5])
        center_m = min(metals, key=lambda i: float(np.linalg.norm(struct[i].coords - center)))

        node = {center_m}
        node_coords = {center_m: struct[center_m].coords}
        q = deque([center_m])
        while q:
            u = q.popleft()
            for v, shift in graph[u]:
                if symbols[v] in self.METALS and v not in node:
                    node.add(v)
                    node_coords[v] = node_coords[u] + shift
                    q.append(v)

        expanded_node = set(node)
        for u in list(node):
            for v, shift in graph[u]:
                if symbols[v] not in self.METALS and v not in expanded_node:
                    expanded_node.add(v)
                    node_coords[v] = node_coords[u] + shift

        # Find all bridging non-metal atoms (like C in carboxylates)
        # that are bonded to at least two distinct atoms in expanded_node (which are non-metals).
        bridging_atoms = set()
        for u in range(len(struct)):
            if symbols[u] in self.METALS or u in expanded_node:
                continue
            
            count = 0
            best_shift = None
            for v, shift in graph[u]:
                if v in expanded_node and symbols[v] not in self.METALS:
                    count += 1
                    if best_shift is None:
                        best_shift = node_coords[v] - shift
            
            if count >= 2:
                bridging_atoms.add(u)
                node_coords[u] = best_shift
                
        expanded_node.update(bridging_atoms)

        linker_comp = set()
        linker_coords = {}
        seeds = []
        for u in expanded_node:
            for v, shift in graph[u]:
                if v not in expanded_node and symbols[v] != "H" and symbols[v] not in self.METALS:
                    seeds.append((v, node_coords[u] + shift))

        global_vis = set()
        for st, st_coord in seeds:
            if st in global_vis:
                continue
            comp = {st}
            comp_coords = {st: st_coord}
            qq = deque([st])
            global_vis.add(st)
            while qq:
                u = qq.popleft()
                for v, shift in graph[u]:
                    if v in global_vis or symbols[v] in self.METALS:
                        continue
                    global_vis.add(v)
                    comp.add(v)
                    comp_coords[v] = comp_coords[u] + shift
                    qq.append(v)
            if len(comp) > len(linker_comp):
                linker_comp = comp
                linker_coords = comp_coords

        stem = Path(mof_path).stem
        # Assemble SBU nodes using coordinate-based neighbor addition
        node_sp = []
        node_co = []
        node_indices = []
        for u in node:
            node_sp.append(symbols[u])
            node_co.append(np.array(node_coords[u], dtype=float))
            node_indices.append(u)

        add_sp = []
        add_co = []
        add_indices = []
        for u in node:
            for v, shift in graph[u]:
                if symbols[v] not in self.METALS:
                    pos = node_coords[u] + shift
                    add_sp.append(symbols[v])
                    add_co.append(pos)
                    add_indices.append(v)
        
        for s, c, idx in zip(add_sp, add_co, add_indices):
            dup = False
            for ex_s, ex_c in zip(node_sp, node_co):
                if ex_s == s and np.linalg.norm(ex_c - c) < 0.8:
                    dup = True
                    break
            if not dup:
                node_sp.append(s)
                node_co.append(c)
                node_indices.append(idx)

        # Find all bridging non-metal atoms (like C in carboxylates)
        # by tracing outward from coordinating atoms (O/N) in the SBU
        bridging_sp = []
        bridging_co = []
        for idx_sbu, sp in enumerate(node_sp):
            if sp not in {"O", "N"}:
                continue
            v = node_indices[idx_sbu]
            for w, shift in graph[v]:
                if symbols[w] in self.METALS or symbols[w] in {"O", "N", "H"}:
                    continue
                
                pos_w = node_co[idx_sbu] + shift
                
                # Count how many coordinating atoms in the SBU this pos_w is bonded to
                bond_count = 0
                for idx_sbu2, sp2 in enumerate(node_sp):
                    if sp2 in {"O", "N"}:
                        d = np.linalg.norm(node_co[idx_sbu2] - pos_w)
                        if self.is_valid_bond(symbols[w], sp2, d):
                            bond_count += 1
                
                if bond_count >= 2:
                    bridging_sp.append(symbols[w])
                    bridging_co.append(pos_w)

        self._append_merged_atoms(node_sp, node_co, bridging_sp, bridging_co, tol=0.8)
        node_written = self._export_mof_component_library(node_sp, node_co, stem, "node")

        linker_written = False
        if linker_comp:
            lk = sorted(linker_comp)
            lsp = [symbols[i] for i in lk]
            lco = [np.array(linker_coords[i], dtype=float) for i in lk]
            linker_written = self._export_mof_component_library(lsp, lco, stem, "linker", orig_indices=lk)

        if node_written or linker_written:
            print("  -> Helper fragments available in mof_nodes_lib/ and mof_linkers_lib/ (fallback export).")
            return True
        return False

    def _try_moffragmentor_node_linker_fragment(self, mof_path, output_path, minimize=False):
        try:
            from moffragmentor import MOF
        except Exception as exc:
            print(f"  moffragmentor unavailable: {exc}")
            return None
        try:
            struct = self._load_clean_structure(mof_path)
            result = MOF.from_cif(mof_path).fragment()
        except Exception as exc:
            print(f"  moffragmentor node+linker failed: {exc}")
            return None

        if getattr(result, "has_1d_sbu", False):
            print("  moffragmentor detected 1D SBU. Skipping moffragmentor node extraction to allow --nmetals slicing via fallback path.")
            return None

        nodes = list(getattr(getattr(result, "nodes", []), "sbus", []))
        linkers = list(getattr(getattr(result, "linkers", []), "sbus", []))
        if not nodes or not linkers:
            return None

        for linker in linkers:
            mol = getattr(linker, "molecule", None)
            if mol is not None:
                linker_species = [str(x) for x in mol.species]
                if any(sp in self.METALS for sp in linker_species):
                    print("  moffragmentor linker contains metal atoms. Skipping moffragmentor extraction to allow fallback path.")
                    return None

        stem = Path(mof_path).stem
        self._export_moffragmentor_library(result, stem)

        center = struct.lattice.get_cartesian_coords([0.5, 0.5, 0.5])
        node = min(nodes, key=lambda s: np.linalg.norm(np.array(getattr(s, "center", np.mean(s.molecule.cart_coords, axis=0))) - center))
        node_sp = [str(x) for x in node.molecule.species]
        node_co = [np.array(c, dtype=float) for c in node.molecule.cart_coords]

        # --- Merge nearby nodes that belong to the same polynuclear SBU ---
        # moffragmentor may split a dinuclear/polynuclear SBU into individual
        # 1-atom metal nodes.  Detect this by checking metal-metal distances
        # (with periodic images) and merge when distance < 3.5 Å.
        _merge_cutoff = 3.5
        _lat = struct.lattice.matrix
        merged_ids = {id(node)}
        changed = True
        while changed:
            changed = False
            node_metals = [node_co[k] for k in range(len(node_sp)) if node_sp[k] in self.METALS]
            for other in nodes:
                if id(other) in merged_ids:
                    continue
                osp = [str(x) for x in other.molecule.species]
                oco = [np.array(c, dtype=float) for c in other.molecule.cart_coords]
                should_merge = False
                best_shift = np.zeros(3)
                best_d = float("inf")
                for ia in (-1, 0, 1):
                    for ib in (-1, 0, 1):
                        for ic in (-1, 0, 1):
                            shift = ia * _lat[0] + ib * _lat[1] + ic * _lat[2]
                            for om_pos in [oco[k] + shift for k in range(len(osp)) if osp[k] in self.METALS]:
                                for nm_pos in node_metals:
                                    d = float(np.linalg.norm(om_pos - nm_pos))
                                    if 0.1 < d < _merge_cutoff and d < best_d:
                                        should_merge = True
                                        best_shift = shift
                                        best_d = d
                if should_merge:
                    for k in range(len(osp)):
                        node_sp.append(osp[k])
                        node_co.append(oco[k] + best_shift)
                    merged_ids.add(id(other))
                    changed = True  # re-scan in case of chains of bridging metals

        if len(merged_ids) > 1:
            print(f"  -> Merged {len(merged_ids)} moffragmentor nodes into one polynuclear SBU.")
        node_ctr = np.mean(node_co, axis=0)

        image_vectors = []
        for ia in (-1, 0, 1):
            for ib in (-1, 0, 1):
                for ic in (-1, 0, 1):
                    image_vectors.append(
                        ia * np.array(struct.lattice.matrix[0], dtype=float)
                        + ib * np.array(struct.lattice.matrix[1], dtype=float)
                        + ic * np.array(struct.lattice.matrix[2], dtype=float)
                    )

        def linker_image_score(linker, image_shift):
            lsp = [str(x) for x in linker.molecule.species]
            lco = [np.array(c, dtype=float) + image_shift for c in linker.molecule.cart_coords]
            metal_bonds = 0
            min_d = float("inf")
            for i, si in enumerate(node_sp):
                for j, sj in enumerate(lsp):
                    d = float(np.linalg.norm(node_co[i] - lco[j]))
                    min_d = min(min_d, d)
                    if (si in self.METALS) != (sj in self.METALS) and self.is_valid_bond(si, sj, d):
                        metal_bonds += 1
            lctr = np.mean(lco, axis=0)
            return (metal_bonds, -min_d, -float(np.linalg.norm(lctr - node_ctr)))

        scored_images = []
        for linker in linkers:
            for image_shift in image_vectors:
                score = linker_image_score(linker, image_shift)
                if score[0] > 0:
                    scored_images.append((score, linker, image_shift))
        if not scored_images:
            return None
        scored_images.sort(key=lambda x: x[0], reverse=True)
        normal_size = len(node_sp) + sum(len(l.molecule) for _, l, _ in scored_images)
        should_minimize = minimize and normal_size >= 50

        selected_images = scored_images[:1] if should_minimize else scored_images
        partial_images = scored_images[1:] if should_minimize else []

        species = []
        coords = []
        partial_capped_h = []
        self._append_merged_atoms(species, coords, node_sp, node_co)
        for _, linker, image_shift in selected_images:
            lsp = [str(x) for x in linker.molecule.species]
            lco = [np.array(c, dtype=float) + image_shift for c in linker.molecule.cart_coords]
            self._append_merged_atoms(species, coords, lsp, lco)
        for _, linker, image_shift in partial_images:
            lsp = [str(x) for x in linker.molecule.species]
            lco = [np.array(c, dtype=float) + image_shift for c in linker.molecule.cart_coords]
            psp, pco, pflags = self._first_connected_ring_fragment(lsp, lco, node_sp, node_co)
            for p_sp, p_coord, p_flag in zip(psp, pco, pflags):
                before = len(species)
                self._append_merged_atoms(species, coords, [p_sp], [p_coord])
                if p_flag and len(species) > before and species[-1] == "H":
                    partial_capped_h.append(len(species) - 1)
        # --- Coordination completion: Ensure full coordination sphere by adding any stray coordinating atoms ---
        all_species_coords = list(zip(species, coords))
        stray_found = False
        capped_central_atoms = set()
        
        for i, sp_m in enumerate(node_sp):
            if sp_m not in self.METALS:
                continue
            m_pos = node_co[i]
            # Find all neighbors in struct (using images)
            for ia in (-1, 0, 1):
                for ib in (-1, 0, 1):
                    for ic in (-1, 0, 1):
                        shift = ia * struct.lattice.matrix[0] + ib * struct.lattice.matrix[1] + ic * struct.lattice.matrix[2]
                        for s_idx, site in enumerate(struct):
                            d = np.linalg.norm(site.coords + shift - m_pos)
                            if 0.1 < d < 2.6: # Bonded
                                # Check if this atom is already in species/coords
                                is_missing = True
                                for ex_sp, ex_co in all_species_coords:
                                    if ex_sp == site.species_string and np.linalg.norm(ex_co - (site.coords + shift)) < 0.5:
                                        is_missing = False
                                        break
                                if is_missing:
                                    # BFS to find the full connected organic component for this stray atom
                                    q_stray = deque([(site.coords + shift, site.species_string, s_idx, (ia, ib, ic))])
                                    visited_stray = {(s_idx, (ia, ib, ic))}
                                    
                                    while q_stray:
                                        curr_pos, curr_sp, curr_si, curr_img = q_stray.popleft()
                                        
                                        # Add to result if not a duplicate
                                        dup_in_result = False
                                        curr_idx_in_res = -1
                                        for ex_idx, (ex_sp, ex_co) in enumerate(all_species_coords):
                                            if ex_sp == curr_sp and np.linalg.norm(ex_co - curr_pos) < 0.5:
                                                dup_in_result = True
                                                curr_idx_in_res = ex_idx
                                                break
                                        if not dup_in_result:
                                            before_len = len(species)
                                            self._append_merged_atoms(species, coords, [curr_sp], [curr_pos])
                                            if len(species) > before_len:
                                                curr_idx_in_res = len(species) - 1
                                                all_species_coords.append((curr_sp, curr_pos))
                                                stray_found = True
                                            else:
                                                # somehow it was a duplicate after all or append failed
                                                continue
                                        capping_hs_added = 0
                                        # Find neighbors of this stray atom to continue BFS or cap
                                        for nia in (-1, 0, 1):
                                            for nib in (-1, 0, 1):
                                                for nic in (-1, 0, 1):
                                                    n_shift = (curr_img[0]+nia)*struct.lattice.matrix[0] + (curr_img[1]+nib)*struct.lattice.matrix[1] + (curr_img[2]+nic)*struct.lattice.matrix[2]
                                                    for n_s_idx, n_site in enumerate(struct):
                                                        n_pos = n_site.coords + n_shift
                                                        nd = np.linalg.norm(n_pos - curr_pos)
                                                        if not self.is_valid_bond(curr_sp, n_site.species_string, nd) or nd < 0.1:
                                                            continue

                                                        if n_site.species_string in self.METALS:
                                                            # If it's a metal NOT in our core node, we need to cap this bond
                                                            is_core_metal = False
                                                            for m_c in node_co:
                                                                if np.linalg.norm(m_c - n_pos) < 0.5:
                                                                    is_core_metal = True
                                                                    break
                                                            if not is_core_metal:
                                                                if curr_sp == "O":
                                                                    h_count_struct = sum(1 for nn in struct.get_neighbors(struct[curr_si], 1.3) if nn.species_string == "H")
                                                                    has_heavy_nonmetal = False
                                                                    central_idx = None
                                                                    for nn in struct.get_neighbors(struct[curr_si], 1.8):
                                                                        if nn.species_string not in self.METALS and nn.species_string != "H":
                                                                            has_heavy_nonmetal = True
                                                                            if nn.species_string in ("C", "P", "S"):
                                                                                central_idx = nn.index
                                                                    
                                                                    if central_idx is not None and central_idx in capped_central_atoms:
                                                                        continue

                                                                    max_h = 1 if has_heavy_nonmetal else 2
                                                                    if (h_count_struct + capping_hs_added) >= max_h:
                                                                        continue
                                                                    if central_idx is not None:
                                                                        capped_central_atoms.add(central_idx)
                                                                # CAP IT
                                                                base = n_pos - curr_pos
                                                                before = len(species)
                                                                capped_h_flags_temp = [False] * (len(species) + 1) # dummy
                                                                self.place_capping_h(curr_idx_in_res, base, self.cap_bond_length(curr_sp), 
                                                                                      species, coords, min_hh=1.2, min_o_contact=1.2, capped_h_flags=capped_h_flags_temp)
                                                                if len(species) > before:
                                                                    # The new H index is before
                                                                    partial_capped_h.append(before)
                                                                    all_species_coords.append((species[before], coords[before]))
                                                                    capping_hs_added += 1
                                                            continue

                                                        if (n_s_idx, (curr_img[0]+nia, curr_img[1]+nib, curr_img[2]+nic)) not in visited_stray:
                                                            visited_stray.add((n_s_idx, (curr_img[0]+nia, curr_img[1]+nib, curr_img[2]+nic)))
                                                            q_stray.append((n_pos, n_site.species_string, n_s_idx, (curr_img[0]+nia, curr_img[1]+nib, curr_img[2]+nic)))

        if stray_found:
            print("  -> Coordination completion: Added stray coordinating groups.")

        recovered_branches = self._recover_open_node_linkers_from_structure(struct, node_sp, node_co, species, coords, minimize=minimize)
        for rsp, rco, rflags in recovered_branches:
            for r_sp, r_coord, r_flag in zip(rsp, rco, rflags):
                before = len(species)
                self._append_merged_atoms(species, coords, [r_sp], [r_coord])
                if r_flag and len(species) > before and species[-1] == "H":
                    partial_capped_h.append(len(species) - 1)

        capped_h_flags = [False] * len(species)
        for hidx in partial_capped_h:
            if 0 <= hidx < len(capped_h_flags):
                capped_h_flags[hidx] = True
        self._cap_path_j_open_oxygens(species, coords, capped_h_flags)
        capped_h_indices = [i for i, is_cap in enumerate(capped_h_flags) if is_cap and species[i] == "H"]
        # Path J keeps helper node/linker heavy atoms fixed. Only capped H
        # coordinates are locally adjusted.
        self.optimize_capped_h_geometry_only(species, coords, capped_h_indices)
        _label = str(output_path or 'mof_fragment')
        species, coords, capped_h_indices = self.fix_odd_electron_multiplicity(species, coords, capped_h_indices, label=_label)

        mol = Molecule(species, coords)
        if output_path:
            mol.to(filename=output_path, fmt="xyz")
            print("  -> MOF Path J (moffragmentor node+linker combine).")
            print(f"  -> Helper fragments available in mof_nodes_lib/ and mof_linkers_lib/.")
            print(f"Final size: {len(species)} atoms.")
            print(f"Saved: {output_path}")
        return FragmentResult(species=species, coords=coords,
                              capped_h=list(capped_h_indices))

    @staticmethod
    def _build_supercell(struct, min_repeat=30.0):
        """Supercell in which no atom meets its own image within min_repeat (A).

        Each supercell atom is stored once, so a ligand that is needed at two
        periodic images is lost at one of them. Long edges alone do not prevent
        that: in a slanted cell a diagonal can be far shorter than any edge (a
        primitive rhombohedral rod MOF has 15 A edges and a 7 A diagonal along
        the rod). Such a cell is first rewritten in its reduced axes, then
        repeated by plane spacing, which bounds every lattice vector."""
        abc = struct.lattice.abc
        dims = [max(1, int(np.ceil(min_repeat / a))) for a in abc]
        dims = [max(3, d) if a < 15.0 else d for d, a in zip(dims, abc)]
        plain = struct * dims
        # In reduced axes the shortest lattice vector is a small combination.
        steps = np.array(list(itertools.product(range(-3, 4), repeat=3)))
        steps = steps[np.any(steps != 0, axis=1)]
        repeats = steps @ plain.lattice.get_lll_reduced_lattice().matrix
        if np.linalg.norm(repeats, axis=1).min() >= min_repeat - 1e-6:
            return plain

        matrix = np.array(struct.lattice.matrix, dtype=float)
        to_reduced = np.rint(struct.lattice.get_lll_reduced_lattice().matrix
                             @ np.linalg.inv(matrix)).astype(int)
        reduced = to_reduced @ matrix
        spacing = 1.0 / np.linalg.norm(np.linalg.inv(reduced), axis=0)
        n = np.ceil(min_repeat / spacing - 1e-9).astype(int)
        supercell = struct.copy()
        supercell.make_supercell(np.diag(n) @ to_reduced, to_unit_cell=True)
        return supercell

    def extract(self, mof_path, center_idx=-1, nmetals=3, output_path="fragment.xyz", minimize=False):
        self.extracted_linkers = []
        print(f"Loading '{mof_path}'...")
        struct = self._load_clean_structure(mof_path)
        self.structure = struct

        combined = self._try_moffragmentor_node_linker_fragment(mof_path, output_path, minimize=minimize)
        if combined is not None:
            return combined
        self._fallback_export_mof_node_linker(mof_path)
        if struct is None:
            struct = self._load_clean_structure(mof_path)
        structure_stem = Path(mof_path).stem
        if nmetals < 1:
            raise ValueError(f"--nmetals must be >= 1 (got {nmetals}).")

        metals = self.METALS
        user_center = center_idx != -1
        if user_center:
            if center_idx < 0 or center_idx >= len(struct):
                raise IndexError(f"--center index {center_idx} is out of range [0, {len(struct)-1}]")
            if struct[center_idx].species_string not in metals:
                raise ValueError(
                    f"--center index {center_idx} is {struct[center_idx].species_string}, not a metal in {sorted(metals)}"
                )

        first = None
        for min_repeat in self._SUPERCELL_REPEATS:
            tried = self._fragment_from_supercell(
                struct, center_idx, nmetals, minimize, structure_stem, min_repeat)
            if first is None:
                first = tried
            if not tried[3]:
                break
            print(f"  -> Fragment runs into its own image in the {min_repeat:.0f} A "
                  "supercell; a ligand is cut there.")
            center_idx = tried[4]
        else:
            # A ligand that never ends (polymer, disordered chain) wraps in any box.
            print("  -> WARNING: still wraps in the largest supercell; keeping the first fragment.")
            tried = first
        final_species, final_coords, self._last_capped_h_indices = tried[:3]

        bool_flags = [i in getattr(self, "_last_capped_h_indices", []) for i in range(len(final_species))]
        final_species, final_coords, bool_flags = self.enforce_single_molecule(final_species, final_coords, bool_flags)
        self._last_capped_h_indices = [i for i, f in enumerate(bool_flags) if f]

        self.optimize_capped_h_geometry_only(final_species, final_coords, self._last_capped_h_indices)
        _label = str(output_path or 'mof_fragment')
        final_species, final_coords, self._last_capped_h_indices = self.fix_odd_electron_multiplicity(final_species, final_coords, self._last_capped_h_indices, label=_label)
        if output_path:
            mol = Molecule(final_species, final_coords)
            mol.to(filename=output_path, fmt="xyz")
            print(f"Saved: {output_path}")
        return FragmentResult(species=final_species, coords=final_coords,
                              capped_h=list(self._last_capped_h_indices))

    @staticmethod
    def _parent_site_index(struct, site):
        """Index in the parent cell of a supercell site."""
        frac = struct.lattice.get_fractional_coords(site.coords)
        delta = np.abs(np.mod(struct.frac_coords - frac + 0.5, 1.0) - 0.5).max(axis=1)
        same = np.array([s.species_string == site.species_string for s in struct])
        return int(np.argmin(np.where(same, delta, np.inf)))

    def _fragment_from_supercell(self, struct, center_idx, nmetals, minimize, structure_stem, min_repeat):
        """Grow the fragment in a supercell that repeats after min_repeat (A).

        Returns (species, coords, capped H indices, wraps, parent index of the
        start metal). `wraps` means the fragment reached across the supercell
        boundary, so an atom it needs in two places is present in only one."""
        metals = self.METALS
        user_center = center_idx != -1
        print("Creating supercell...")
        supercell = self._build_supercell(struct, min_repeat)

        sc_center_cart = supercell.lattice.get_cartesian_coords([0.5, 0.5, 0.5])
        best_dist = float("inf")
        sc_center_idx = -1

        if not user_center:
            for i, site in enumerate(supercell):
                if site.species_string not in metals:
                    continue
                d = np.linalg.norm(site.coords - sc_center_cart)
                if d < best_dist:
                    best_dist = d
                    sc_center_idx = i
        else:
            target_site = struct[center_idx]
            target_frac = np.array(target_site.frac_coords)
            for i, site in enumerate(supercell):
                if site.species_string != target_site.species_string:
                    continue
                parent_frac = np.mod(struct.lattice.get_fractional_coords(site.coords), 1.0)
                frac_delta = np.abs(np.mod(parent_frac - target_frac + 0.5, 1.0) - 0.5)
                if np.max(frac_delta) > 1e-3:
                    continue
                d = np.linalg.norm(site.coords - sc_center_cart)
                if d < best_dist:
                    best_dist = d
                    sc_center_idx = i

        if sc_center_idx == -1:
            if user_center:
                raise ValueError(f"Could not map --center index {center_idx} into the generated supercell.")
            raise ValueError("No metal found in the input structure.")
        sc_center_site = supercell[sc_center_idx]

        print("Detecting topology...")
        sbu_all_neighs = supercell.get_all_neighbors(r=3.6)
        sbu_metals = {sc_center_idx}
        sbu_queue = deque([sc_center_idx])
        is_infinite_sbu = False
        while sbu_queue:
            curr = sbu_queue.popleft()
            for n in sbu_all_neighs[curr]:
                if n.species_string in metals and n.index not in sbu_metals:
                    sbu_metals.add(n.index)
                    sbu_queue.append(n.index)
            if len(sbu_metals) > 20:
                is_infinite_sbu = True
                break

        if not is_infinite_sbu and len(sbu_metals) > 1:
            coords = np.array([supercell[i].coords for i in sbu_metals])
            dists = np.sqrt(((coords[:, None, :] - coords[None, :, :]) ** 2).sum(axis=-1))
            if dists.max() > min(struct.lattice.abc) * 0.5:
                is_infinite_sbu = True

        zif_mode = False
        if not is_infinite_sbu and len(sbu_metals) == 1:
            first_shell = supercell.get_neighbors(sc_center_site, 2.3)
            n_neighbors = sum(1 for n in first_shell if n.species_string == "N")
            if n_neighbors >= 3:
                zif_mode = True

        sc_neighbors = supercell.get_neighbors(sc_center_site, self.radius)
        initial_indices = {sc_center_idx}
        for n in sc_neighbors:
            if zif_mode:
                if n.species_string not in metals:
                    initial_indices.add(n.index)
            elif not is_infinite_sbu:
                initial_indices.add(n.index)
            else:
                if n.species_string not in metals:
                    initial_indices.add(n.index)

        is_one_node_paddlewheel = self._one_node_paddlewheel_family(structure_stem)
        is_cu_paddlewheel_pair = (
            is_one_node_paddlewheel
            and len(sbu_metals) == 2
            and all(supercell[m].species_string == "Cu" for m in sbu_metals)
        )

        if is_infinite_sbu:
            print(f"  -> Path B (Infinite). Metals: {nmetals}")
            all_sc_m = []
            for i, site in enumerate(supercell):
                if site.species_string in metals:
                    all_sc_m.append((np.linalg.norm(site.coords - sc_center_site.coords), i))
            all_sc_m.sort()
            core_metals = {idx for _, idx in all_sc_m[:nmetals]}
            if len(core_metals) < nmetals:
                raise ValueError(
                    f"Requested --nmetals={nmetals}, but only found {len(core_metals)} metals in generated supercell."
                )
            initial_indices.update(core_metals)
            is_path_c = False
        elif len(sbu_metals) == 2 and not minimize and not is_cu_paddlewheel_pair:
            print(f"  -> Path C (Discrete, 2 SBUs). Auto-detected small SBU size: {len(sbu_metals)}")
            c0 = np.mean([supercell[m].coords for m in sbu_metals], axis=0)
            q = deque([(list(sbu_metals)[0], 0)])
            visited = set(sbu_metals)
            struct_all_neighs = supercell.get_all_neighbors(r=3.6)

            found_sbus = []
            while q:
                curr_idx, dist = q.popleft()
                curr_site = supercell[curr_idx]
                for n in struct_all_neighs[curr_idx]:
                    n_idx = n.index
                    n_dist = np.linalg.norm(n.coords - curr_site.coords)
                    if not self.is_valid_bond(n.species_string, curr_site.species_string, n_dist):
                        continue
                    if n.species_string in metals and n_idx not in sbu_metals:
                        m_comp = {n_idx}
                        mq = deque([n_idx])
                        mv = {n_idx}
                        while mq:
                            mc = mq.popleft()
                            for mn in struct_all_neighs[mc]:
                                if mn.species_string in metals and mn.index not in mv:
                                    md = np.linalg.norm(mn.coords - supercell[mc].coords)
                                    if md < 3.6:
                                        mv.add(mn.index)
                                        m_comp.add(mn.index)
                                        mq.append(mn.index)
                        if len(m_comp) == len(sbu_metals):
                            c1 = np.mean([supercell[m].coords for m in m_comp], axis=0)
                            if not any(np.linalg.norm(x[2] - c1) < 1.0 for x in found_sbus):
                                found_sbus.append((m_comp, dist + 1, c1))
                    elif n_idx not in visited:
                        visited.add(n_idx)
                        q.append((n_idx, dist + 1))

            if not found_sbus:
                all_metal_indices = [i for i, s in enumerate(supercell) if s.species_string in metals]
                seen_m = set()
                metal_components = []
                for m in all_metal_indices:
                    if m in seen_m:
                        continue
                    comp = {m}
                    mq = deque([m])
                    seen_m.add(m)
                    while mq:
                        mc = mq.popleft()
                        for mn in struct_all_neighs[mc]:
                            if mn.species_string in metals and mn.index not in seen_m:
                                md = np.linalg.norm(mn.coords - supercell[mc].coords)
                                if md < 3.6:
                                    seen_m.add(mn.index)
                                    comp.add(mn.index)
                                    mq.append(mn.index)
                    metal_components.append(comp)

                c_ref = np.mean([supercell[m].coords for m in sbu_metals], axis=0)
                fallback_candidates = []
                for comp in metal_components:
                    if len(comp) != len(sbu_metals):
                        continue
                    c_comp = np.mean([supercell[m].coords for m in comp], axis=0)
                    if np.linalg.norm(c_comp - c_ref) < 1.0:
                        continue
                    fallback_candidates.append((np.linalg.norm(c_comp - c_ref), comp, c_comp))

                if fallback_candidates:
                    fallback_candidates.sort(key=lambda x: x[0])
                    best_dist, best_comp, best_center = fallback_candidates[0]
                    print(f"     Fallback Path C: selected nearest matching SBU at {best_dist:.2f} A")
                    found_sbus.append((best_comp, 1, best_center))

            if found_sbus:
                c1 = np.mean([supercell[m].coords for m in sbu_metals], axis=0)
                found_sbus.sort(key=lambda x: np.linalg.norm(x[2] - c1))
                max_candidates = min(20, len(found_sbus))
                candidates_to_test = found_sbus[:max_candidates]
                print(f"     Testing {len(candidates_to_test)} SBU candidates to minimize atom count...")

                best_size = float("inf")
                best_result = None
                best_dist = float("inf")
                best_valid_size = float("inf")
                best_valid_result = None
                best_valid_dist = float("inf")
                expected_metals = len(sbu_metals) * 2
                for idx, candidate in enumerate(candidates_to_test):
                    test_core = set(sbu_metals) | candidate[0]
                    test_init = set(initial_indices) | test_core
                    sp, co = self._get_fragment(
                        test_core,
                        test_init,
                        supercell,
                        sc_center_idx,
                        is_infinite_sbu,
                        nmetals,
                        minimize,
                        zif_mode,
                    )
                    # _get_fragment records its caps on self; keep each
                    # candidate's own list. Reading it after the loop gave the
                    # chosen fragment the LAST candidate's indices (e.g.
                    # ADASOP's 300-atom pick inherited a 534-atom candidate's
                    # list, so no cap was known to the parity repair or the
                    # QA report).
                    cand_caps = list(getattr(self, "_last_capped_h_indices", []))
                    cand_wraps = self._fragment_wraps
                    sz = len(sp)
                    metal_ct = sum(1 for x in sp if x in metals)
                    dist_val = np.linalg.norm(candidate[2] - c1)
                    print(f"       Candidate {idx + 1} (dist {dist_val:.2f} A) -> {sz} atoms, {metal_ct} metals")
                    if sz < best_size or (sz == best_size and dist_val < best_dist):
                        best_size = sz
                        best_result = (sp, co, cand_caps, cand_wraps)
                        best_dist = dist_val
                    if metal_ct >= expected_metals:
                        if sz < best_valid_size or (sz == best_valid_size and dist_val < best_valid_dist):
                            best_valid_size = sz
                            best_valid_result = (sp, co, cand_caps, cand_wraps)
                            best_valid_dist = dist_val

                if best_valid_result is not None:
                    print(f"     Selected metal-complete SBU candidate yielding {best_valid_size} atoms.")
                    final_species, final_coords, self._last_capped_h_indices, self._fragment_wraps = best_valid_result
                else:
                    print(f"     No metal-complete candidate found. Selected smallest candidate yielding {best_size} atoms.")
                    final_species, final_coords, self._last_capped_h_indices, self._fragment_wraps = best_result
            else:
                print("     Could not find adjacent SBU. Reverting to 1 SBU.")
                core_metals = set(sbu_metals)
                initial_indices.update(core_metals)
                final_species, final_coords = self._get_fragment(
                    core_metals,
                    initial_indices,
                    supercell,
                    sc_center_idx,
                    is_infinite_sbu,
                    nmetals,
                    minimize,
                    zif_mode,
                )

            is_path_c = True
        else:
            if zif_mode:
                print(f"  -> Path D (ZIF-like). SBU size: {len(sbu_metals)}")
            else:
                print(f"  -> Path A (Discrete). SBU size: {len(sbu_metals)}")
            core_metals = sbu_metals
            initial_indices.update(core_metals)
            is_path_c = False

        if not is_path_c:
            final_species, final_coords = self._get_fragment(
                core_metals,
                initial_indices,
                supercell,
                sc_center_idx,
                is_infinite_sbu,
                nmetals,
                minimize,
                zif_mode,
            )

        return (final_species, final_coords, list(self._last_capped_h_indices),
                self._fragment_wraps, self._parent_site_index(struct, sc_center_site))

    def _get_fragment(self, core_metals, initial_indices, supercell, sc_center_idx, is_infinite_sbu, nmetals, minimize, zif_mode=False):
        metals = self.METALS
        sc_all_neighbors = supercell.get_all_neighbors(r=3.0)

        seeded = set()
        for idx in initial_indices:
            if supercell[idx].species_string in metals and idx not in core_metals:
                continue
            seeded.add(idx)
        final_indices = set(seeded)
        queue = deque(seeded)
        visited = set(seeded)
        broken_bonds = []

        unwrapped_coords = {idx: supercell[idx].coords for idx in initial_indices}

        while queue:
            curr_idx = queue.popleft()
            curr_site = supercell[curr_idx]

            if is_infinite_sbu and curr_site.species_string in metals and curr_idx != sc_center_idx:
                continue
            if (not is_infinite_sbu) and curr_site.species_string in metals and curr_idx not in core_metals:
                continue

            for n in sc_all_neighbors[curr_idx]:
                n_idx = n.index
                n_dist = np.linalg.norm(n.coords - curr_site.coords)
                if not self.is_valid_bond(n.species_string, curr_site.species_string, n_dist):
                    continue

                if n.species_string in metals:
                    if n_idx not in core_metals:
                        unwrapped_nb_pos = unwrapped_coords[curr_idx] + self._get_mic_vector(supercell, curr_site.coords, n.coords)
                        broken_bonds.append((curr_idx, unwrapped_nb_pos))
                    elif n_idx not in visited:
                        final_indices.add(n_idx)
                        visited.add(n_idx)
                        queue.append(n_idx)
                        unwrapped_coords[n_idx] = unwrapped_coords[curr_idx] + self._get_mic_vector(supercell, curr_site.coords, n.coords)
                elif n_idx not in visited:
                    final_indices.add(n_idx)
                    visited.add(n_idx)
                    queue.append(n_idx)
                    unwrapped_coords[n_idx] = unwrapped_coords[curr_idx] + self._get_mic_vector(supercell, curr_site.coords, n.coords)

        if is_infinite_sbu and nmetals > 1:
            print("Completing coordination for edge metals...")
            edge_metals = core_metals - {sc_center_idx}
            comp_queue = deque(edge_metals)

            while comp_queue:
                idx = comp_queue.popleft()
                site = supercell[idx]

                if site.species_string in metals and idx not in core_metals:
                    continue

                for n in sc_all_neighbors[idx]:
                    n_idx = n.index
                    n_dist = np.linalg.norm(n.coords - site.coords)
                    if not self.is_valid_bond(n.species_string, site.species_string, n_dist):
                        continue

                    if n.species_string in metals:
                        if n_idx not in core_metals:
                            unwrapped_nb_pos = unwrapped_coords[idx] + self._get_mic_vector(supercell, site.coords, n.coords)
                            broken_bonds.append((idx, unwrapped_nb_pos))
                    elif n_idx not in visited:
                        # Follow the ligand, not just its donor atom. A ligand
                        # with no atom inside the radius otherwise stayed as a
                        # bare O on the edge metal (MOF-74 rods at radius 4),
                        # and a water or hydroxide lost its H.
                        final_indices.add(n_idx)
                        visited.add(n_idx)
                        comp_queue.append(n_idx)
                        unwrapped_coords[n_idx] = unwrapped_coords[idx] + self._get_mic_vector(supercell, site.coords, n.coords)

        print("Pruning partial linkers...")
        organic_indices = {idx for idx in final_indices if supercell[idx].species_string not in metals}
        local_adj = {idx: [] for idx in final_indices}
        for idx in final_indices:
            s1 = supercell[idx]
            for n in sc_all_neighbors[idx]:
                if n.index in final_indices:
                    nd = np.linalg.norm(n.coords - s1.coords)
                    if self.is_valid_bond(s1.species_string, n.species_string, nd):
                        local_adj[idx].append(n.index)

        org_visited = set()
        components = []
        for seed in organic_indices:
            if seed in org_visited:
                continue
            component = {seed}
            org_visited.add(seed)
            q = deque([seed])
            while q:
                cur = q.popleft()
                for nb in local_adj[cur]:
                    if nb not in org_visited and supercell[nb].species_string not in metals:
                        org_visited.add(nb)
                        component.add(nb)
                        q.append(nb)
            if component:
                components.append(component)

        normal_size_estimate = len(final_indices) + len(broken_bonds)
        should_minimize = minimize and normal_size_estimate >= 50

        if should_minimize:
            partial_to_remove = set()
            bridge_atoms_to_cap = []
            linker_evaluations = []

            for comp in components:
                touching_metals = set()
                bridge_atoms = set()
                for atom_idx in comp:
                    for nb in local_adj[atom_idx]:
                        if nb in core_metals:
                            touching_metals.add(nb)
                            bridge_atoms.add(atom_idx)

                remove_cond = len(touching_metals) < 1
                if remove_cond:
                    atoms_to_cut = comp - bridge_atoms
                    partial_to_remove.update(atoms_to_cut)
                    for ba in bridge_atoms:
                        removed_neighbor_coords = []
                        for nb in local_adj[ba]:
                            if nb in atoms_to_cut:
                                removed_neighbor_coords.append(unwrapped_coords[nb])
                        if removed_neighbor_coords:
                            bridge_atoms_to_cap.append((ba, removed_neighbor_coords))
                    continue

                keep_linker = False
                linker_evaluations.append((comp, bridge_atoms, keep_linker))

            if linker_evaluations:
                # Sort in descending order of size to find the largest linker
                linker_evaluations.sort(key=lambda x: len(x[0]), reverse=True)
                # Keep exactly the largest linker full
                linker_evaluations[0] = (linker_evaluations[0][0], linker_evaluations[0][1], True)

            for comp, bridge_atoms, keep_linker in linker_evaluations:
                if not keep_linker:
                    comp_hadj = {ka: [nb for nb in local_adj[ka] if nb in comp] for ka in comp}
                    comp_smap = {ka: supercell[ka].species_string for ka in comp}
                    keep_atoms = self._get_first_ring_keep_heavy(comp_hadj, bridge_atoms, species_map=comp_smap)

                    atoms_to_cut = comp - keep_atoms
                    partial_to_remove.update(atoms_to_cut)

                    for ka in keep_atoms:
                        removed_neighbor_coords = []
                        for nb in local_adj[ka]:
                            if nb in atoms_to_cut:
                                removed_neighbor_coords.append(unwrapped_coords[nb])
                        if removed_neighbor_coords:
                            bridge_atoms_to_cap.append((ka, removed_neighbor_coords))
        else:
            partial_to_remove = set()
            bridge_atoms_to_cap = []
            for comp in components:
                touching_metals = set()
                bridge_atoms = set()
                for atom_idx in comp:
                    for nb in local_adj[atom_idx]:
                        if nb in core_metals:
                            touching_metals.add(nb)
                            bridge_atoms.add(atom_idx)
                remove_cond = len(touching_metals) < 1
                if remove_cond:
                    atoms_to_cut = comp - bridge_atoms
                    partial_to_remove.update(atoms_to_cut)
                    for ba in bridge_atoms:
                        removed_neighbor_coords = []
                        for nb in local_adj[ba]:
                            if nb in atoms_to_cut:
                                removed_neighbor_coords.append(unwrapped_coords[nb])
                        if removed_neighbor_coords:
                            bridge_atoms_to_cap.append((ba, removed_neighbor_coords))

        if partial_to_remove:
            final_indices -= partial_to_remove
            broken_bonds = [(l, n) for l, n in broken_bonds if l not in partial_to_remove]

        for idx in list(final_indices):
            site_sp = supercell[idx].species_string
            if site_sp == "C":
                removed_coords = []
                for n in sc_all_neighbors[idx]:
                    if n.index not in final_indices:
                        mic_v = self._get_mic_vector(supercell, supercell[idx].coords, n.coords)
                        mic_d = np.linalg.norm(mic_v)
                        if self.is_valid_bond("C", n.species_string, mic_d):
                            nb_pos = unwrapped_coords[idx] + mic_v
                            removed_coords.append(nb_pos)
                if removed_coords and idx not in {ba for ba, _ in bridge_atoms_to_cap}:
                    bridge_atoms_to_cap.append((idx, removed_coords))

        heavy_indices = [idx for idx in final_indices if supercell[idx].species_string != "H"]
        if heavy_indices:
            heavy_adj = {idx: [] for idx in heavy_indices}
            heavy_set = set(heavy_indices)
            for idx in heavy_indices:
                s1 = supercell[idx]
                for n in sc_all_neighbors[idx]:
                    if n.index in heavy_set:
                        nd = np.linalg.norm(n.coords - s1.coords)
                        if self.is_valid_bond(s1.species_string, n.species_string, nd):
                            heavy_adj[idx].append(n.index)

            comps = []
            vis = set()
            for idx in heavy_indices:
                if idx in vis:
                    continue
                q = deque([idx])
                vis.add(idx)
                comp = {idx}
                while q:
                    cur = q.popleft()
                    for nb in heavy_adj[cur]:
                        if nb not in vis:
                            vis.add(nb)
                            comp.add(nb)
                            q.append(nb)
                comps.append(comp)

            if len(comps) > 1:
                comp_core = [set(i for i in comp if i in core_metals) for comp in comps]
                comp_metal_ct = [sum(1 for i in comp if supercell[i].species_string in metals) for comp in comps]

                full_cover = [k for k, cset in enumerate(comp_core) if len(cset) == len(core_metals)]
                if full_cover:
                    best_k = max(full_cover, key=lambda k: (comp_metal_ct[k], -len(comps[k])))
                    keep_heavy = set(comps[best_k])
                else:
                    uncovered = set(core_metals)
                    chosen = []
                    remaining = set(range(len(comps)))
                    while uncovered and remaining:
                        best_k = max(
                            remaining,
                            key=lambda k: (len(comp_core[k] & uncovered), comp_metal_ct[k], -len(comps[k])),
                        )
                        gain = comp_core[best_k] & uncovered
                        if not gain:
                            break
                        chosen.append(best_k)
                        uncovered -= gain
                        remaining.remove(best_k)
                    if chosen:
                        keep_heavy = set().union(*[comps[k] for k in chosen])
                    else:
                        def comp_key(comp):
                            core_count = sum(1 for i in comp if i in core_metals)
                            metal_count = sum(1 for i in comp if supercell[i].species_string in metals)
                            return (core_count, metal_count, len(comp))
                        keep_heavy = max(comps, key=comp_key)
                final_indices = {idx for idx in final_indices if (idx in keep_heavy) or (supercell[idx].species_string == "H")}
                broken_bonds = [(l, n) for l, n in broken_bonds if l in final_indices]

        anchor_idx = sc_center_idx if sc_center_idx in final_indices else next(iter(final_indices))
        old_unwrapped = {idx: np.array(unwrapped_coords[idx]) for idx in final_indices if idx in unwrapped_coords}
        rebuilt_unwrapped = {anchor_idx: np.array(supercell[anchor_idx].coords)}
        q = deque([anchor_idx])
        while q:
            cur = q.popleft()
            cur_site = supercell[cur]
            cur_frac = np.array(cur_site.frac_coords)
            cur_pos = rebuilt_unwrapped[cur]
            for n in sc_all_neighbors[cur]:
                nb = n.index
                if nb not in final_indices or nb in rebuilt_unwrapped:
                    continue
                d = np.linalg.norm(n.coords - cur_site.coords)
                if not self.is_valid_bond(cur_site.species_string, n.species_string, d):
                    continue
                rebuilt_unwrapped[nb] = cur_pos + (n.coords - cur_site.coords)
                q.append(nb)
        for idx in final_indices:
            if idx not in rebuilt_unwrapped:
                rebuilt_unwrapped[idx] = np.array(unwrapped_coords[idx])
        unwrapped_coords.update(rebuilt_unwrapped)

        # A bond whose two atoms ended up apart closes a loop through the
        # supercell boundary: one of them is needed at two periodic images.
        self._fragment_wraps = any(
            n.index in final_indices
            and self.is_valid_bond(supercell[idx].species_string, n.species_string,
                                   np.linalg.norm(n.coords - supercell[idx].coords))
            and np.linalg.norm((unwrapped_coords[n.index] - unwrapped_coords[idx])
                               - (n.coords - supercell[idx].coords)) > 1.0
            for idx in final_indices for n in sc_all_neighbors[idx])

        delta_by_idx = {}
        for idx in final_indices:
            if idx in old_unwrapped:
                delta_by_idx[idx] = unwrapped_coords[idx] - old_unwrapped[idx]
        if delta_by_idx:
            new_broken = []
            for l, npos in broken_bonds:
                shift = delta_by_idx.get(l, np.zeros(3))
                new_broken.append((l, np.array(npos) + shift))
            broken_bonds = new_broken

            shifted_bridge = []
            for ba, removed_coords in bridge_atoms_to_cap:
                shift = delta_by_idx.get(ba, np.zeros(3))
                shifted_bridge.append((ba, [np.array(rc) + shift for rc in removed_coords]))
            bridge_atoms_to_cap = shifted_bridge

        ordered_indices = sorted(final_indices)
        sites = [supercell[idx] for idx in ordered_indices]
        species = [s.species_string for s in sites]
        coords = [unwrapped_coords[idx] for idx in ordered_indices]
        capped_h_flags = [False] * len(species)
        local_index = {sc_idx: i for i, sc_idx in enumerate(ordered_indices)}

        bonds_by_ligand = {}
        for lid, unwrapped_m_pos in broken_bonds:
            if lid not in bonds_by_ligand:
                bonds_by_ligand[lid] = []
            bonds_by_ligand[lid].append(unwrapped_m_pos)

        bridge_cap_map = {}
        for ba_idx, removed_coords in bridge_atoms_to_cap:
            if ba_idx not in bridge_cap_map:
                bridge_cap_map[ba_idx] = []
            for rc in removed_coords:
                rc_arr = np.array(rc)
                if not any(np.linalg.norm(rc_arr - np.array(existing)) < 0.3 for existing in bridge_cap_map[ba_idx]):
                    bridge_cap_map[ba_idx].append(rc_arr)

        # O this block is about to cap: a carboxylate whose two O both lost a
        # metal takes ONE acid H, so each O asks whether its sibling is
        # also pending and ranks first.
        pending_o = {local_index[k] for k in list(bridge_cap_map) + list(bonds_by_ligand)
                     if k in local_index and supercell[k].species_string == "O"}

        for ba_idx, removed_coords in bridge_cap_map.items():
            ba_site = supercell[ba_idx]
            ba_pos = np.array(unwrapped_coords[ba_idx])
            bl = self.cap_bond_length(ba_site.species_string)
            parent_local_idx = local_index.get(ba_idx)
            if parent_local_idx is None:
                continue
            # A nitrile N that donated to the cut metal is complete.
            if self._is_complete_sp_atom(parent_local_idx, species, coords):
                continue

            if ba_site.species_string == "O":
                if self.oxygen_already_protonated(parent_local_idx, species, coords):
                    continue
                if self._carboxylate_cap_veto(parent_local_idx, species, coords, pending_o):
                    continue
                avg_vec = np.zeros(3)
                for rc in removed_coords:
                    avg_vec = avg_vec + (rc - ba_pos)
                self.place_capping_h(parent_local_idx, avg_vec, bl, species, coords, min_hh=1.5, capped_h_flags=capped_h_flags)
            else:
                for rc in removed_coords:
                    vec = rc - ba_pos
                    self.place_capping_h(parent_local_idx, vec, bl, species, coords, min_hh=1.5, capped_h_flags=capped_h_flags)

        already_capped = {ba_idx for ba_idx, _ in bridge_atoms_to_cap}

        for lid, missing_coords in bonds_by_ligand.items():
            if lid in already_capped:
                continue
            lsite = supercell[lid]
            lpos = unwrapped_coords[lid]
            kept = 0
            for n in sc_all_neighbors[lid]:
                if n.index in final_indices:
                    d = np.linalg.norm(n.coords - lsite.coords)
                    if self.is_valid_bond(n.species_string, lsite.species_string, d):
                        kept = kept + 1
            if lsite.species_string == "O" and kept >= 2:
                continue
            avg_vec = np.zeros(3)
            for c in missing_coords:
                avg_vec = avg_vec + (c - lpos)
            if np.linalg.norm(avg_vec) > 0:
                bl = self.cap_bond_length(lsite.species_string)
                parent_local_idx = local_index.get(lid)
                if parent_local_idx is not None:
                    # A nitrile N that donated to the cut metal is complete.
                    if self._is_complete_sp_atom(parent_local_idx, species, coords):
                        continue
                    if species[parent_local_idx] == "O" and self.oxygen_already_protonated(parent_local_idx, species, coords):
                        continue
                    if species[parent_local_idx] == "O" and self._carboxylate_cap_veto(
                            parent_local_idx, species, coords, pending_o):
                        continue
                    self.place_capping_h(parent_local_idx, avg_vec, bl, species, coords, min_hh=1.5, capped_h_flags=capped_h_flags)

        # Ensure undercoordinated aromatic ring carbons (e.g. from CIF files like LOTTEW.cif
        # where crystallographic Hydrogens were omitted) receive exactly 1 C-H capping Hydrogen.
        for i, sp in enumerate(species):
            if sp != "C":
                continue
            # An alkyne C also has two C partners and no H, but at ~180 deg it
            # is complete; capping it turned C#C into CH=CH.
            if self._is_complete_sp_atom(i, species, coords):
                continue
            cpos = np.array(coords[i])
            c_nbs = []
            o_nbs = []
            h_nbs = 0
            for j, (sp2, p2) in enumerate(zip(species, coords)):
                if i == j:
                    continue
                d = np.linalg.norm(cpos - np.array(p2))
                if sp2 == "C" and d < 1.8:
                    c_nbs.append(np.array(p2))
                # A heteroatom neighbour counts by the same rule that kept the
                # bond in this fragment. A fixed 1.8 A missed C-P (1.80-1.86),
                # C-S, C-Br and C-I, so a phosphonate ring carbon (RAXCAW,
                # XOJWID) looked two-coordinate and received an "aromatic" H
                # placed 0.73-0.85 A from its own P. For O/N/F this is the
                # same 1.8 A as before; metals are still not counted.
                elif sp2 != "H" and self.is_valid_bond("C", sp2, d):
                    o_nbs.append(np.array(p2))
                elif sp2 == "H" and d < 1.2:
                    h_nbs += 1

            total_val = len(c_nbs) + len(o_nbs) + h_nbs
            if len(c_nbs) == 2 and total_val == 2:
                v1 = c_nbs[0] - cpos
                v2 = c_nbs[1] - cpos
                v1_n = np.linalg.norm(v1)
                v2_n = np.linalg.norm(v2)
                if v1_n > 0 and v2_n > 0:
                    v1 = v1 / v1_n
                    v2 = v2 / v2_n
                    base_vec = -(v1 + v2)
                    if np.linalg.norm(base_vec) < 1e-3:
                        base_vec = np.cross(v1, [0, 0, 1])
                    bl = self.cap_bond_length("C")
                    self.place_capping_h(i, base_vec, bl, species, coords, min_hh=1.5, min_o_contact=1.1, capped_h_flags=capped_h_flags)



        if not minimize:
            heavy_idx = [i for i, s in enumerate(species) if s != "H"]
            if heavy_idx:
                heavy_adj = {i: [] for i in heavy_idx}
                for a in range(len(heavy_idx)):
                    i = heavy_idx[a]
                    ci = np.array(coords[i])
                    for b in range(a + 1, len(heavy_idx)):
                        j = heavy_idx[b]
                        d = np.linalg.norm(ci - np.array(coords[j]))
                        if self.is_valid_bond(species[i], species[j], d):
                            heavy_adj[i].append(j)
                            heavy_adj[j].append(i)

                comps = []
                vis = set()
                for i in heavy_idx:
                    if i in vis:
                        continue
                    q = deque([i])
                    vis.add(i)
                    comp = {i}
                    while q:
                        cur = q.popleft()
                        for nb in heavy_adj[cur]:
                            if nb not in vis:
                                vis.add(nb)
                                comp.add(nb)
                                q.append(nb)
                    comps.append(comp)

                if len(comps) > 1:
                    metal_counts = [sum(1 for i in comp if species[i] in metals) for comp in comps]
                    max_m = max(metal_counts)
                    if max_m > 0:
                        keep_heavy = set().union(*[comp for comp, m in zip(comps, metal_counts) if m == max_m])
                    else:
                        keep_heavy = max(comps, key=len)
                    keep = set(keep_heavy)
                    for i, s in enumerate(species):
                        if s != "H":
                            continue
                        ci = np.array(coords[i])
                        for j in keep_heavy:
                            d = np.linalg.norm(ci - np.array(coords[j]))
                            if self.is_valid_bond("H", species[j], d):
                                keep.add(i)
                                break
                    species = [s for i, s in enumerate(species) if i in keep]
                    coords = [c for i, c in enumerate(coords) if i in keep]
                    capped_h_flags = [f for i, f in enumerate(capped_h_flags) if i in keep]

        self._last_capped_h_indices = [i for i, f in enumerate(capped_h_flags) if f and species[i] == "H"]
        return species, coords


class COFFragmenter(BaseFragmenter):
    COV_RAD = {
        "H": 0.31,
        "B": 0.84,
        "C": 0.76,
        "N": 0.71,
        "O": 0.66,
        "F": 0.57,
        "Si": 1.11,
        "P": 1.07,
        "S": 1.05,
        "Cl": 1.02,
        "Br": 1.20,
        "I": 1.39,
    }

    # Metal centres of metallo-COF macrocycles (metallophthalocyanine,
    # metalloporphyrin, salen-type, etc.). Without this, COV_RAD.get(metal,
    # 0.77) falls back to a carbon-like radius: a real M-N coordination bond
    # (e.g. Zn-N in a ZnN4 phthalocyanine core, ~1.98-2.01 A) then exceeds the
    # covalent-radius-sum cutoff and is silently dropped from the bond graph.
    # For any metallo-COF whose framework has no cleavable node/linker
    # linkage (no imine/boroxine/dioxin/benzoxazole cut site for
    # coffragmentor.py to find, e.g. a phthalocyanine sheet where the
    # macrocycle itself IS the repeat unit), that graph is all Path A-D in
    # this file has to work with - a disconnected metal atom is then invisible
    # to every BFS here and is silently deleted from the output entirely,
    # defeating the point of a "metallo"-COF fragment. Path J
    # (coffragmentor.py) is unaffected; it resolves its own bonding.
    METALS = {
        "Li", "Na", "K", "Rb", "Cs",
        "Mg", "Ca", "Sr", "Ba",
        "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn",
        "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd",
        "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg",
    }
    _KEEP_METALS_IN_BLOCKS = True
    _PARITY_IGNORES_METALS = True

    def _strip_discrete_guests(self, struct, label=""):
        """Remove molecules that are not part of the periodic framework.

        A counter-ion or pore guest is a finite molecule: walking its bonds
        never reaches another image of itself, while every framework
        component (3D net, or a 2D layer) does. 93 is a cationic Co network
        with BF4- in its pores and no recognised linkage; the fallback took
        the lone boron as its B/O "node" and returned BF4- as the fragment.
        coffragmentor already drops such pieces (no severed bond); this does
        the same for the paths that build their own graph. Nothing is removed
        when no component is periodic (a molecular model).
        """
        n = len(struct)
        sym = [s.specie.symbol if s.is_ordered else
               max(s.species.items(), key=lambda kv: kv[1])[0].symbol for s in struct]
        nbrs = [[] for _ in range(n)]
        for i, ns in enumerate(struct.get_all_neighbors(2.6)):
            for nb in ns:
                if self.is_valid_bond(sym[i], sym[nb.index], float(nb.nn_distance)):
                    nbrs[i].append((nb.index, tuple(int(round(x)) for x in nb.image)))
        offset, comps = {}, []
        for seed in range(n):
            if seed in offset:
                continue
            offset[seed] = (0, 0, 0)
            members, periodic, q = [seed], False, deque([seed])
            while q:
                u = q.popleft()
                for v, img in nbrs[u]:
                    ov = tuple(a + b for a, b in zip(offset[u], img))
                    if v not in offset:
                        offset[v] = ov
                        members.append(v)
                        q.append(v)
                    elif offset[v] != ov:
                        periodic = True
            comps.append((members, periodic))
        if not any(p for _, p in comps):
            return struct
        drop = [i for members, p in comps if not p for i in members]
        if not drop:
            return struct
        formulas = Counter(
            "".join(f"{el}{c if c > 1 else ''}" for el, c in sorted(Counter(sym[i] for i in m).items()))
            for m, p in comps if not p)
        clean = struct.copy()
        clean.remove_sites(sorted(drop))
        print(f"  -> COF guests removed{label}: "
              + ", ".join(f"{k} x{v}" for k, v in formulas.items())
              + " (discrete molecules/ions, not part of the periodic framework).")
        return clean

    def __init__(self, radius=6.0, layer_mode="auto"):
        super().__init__(radius=radius)
        allowed = {"auto", "monomer", "dimer"}
        if layer_mode not in allowed:
            raise ValueError(f"layer_mode must be one of {sorted(allowed)}")
        self.layer_mode = layer_mode
        self.partner_vec = None
        self.partner_op = None

    def _rad(self, sym):
        return self.COV_RAD.get(sym, 0.77)

    def is_valid_bond(self, s1, s2, dist):
        if s1 == "H" and s2 == "H":
            # Two hydrogens are never bonded to each other in a COF. The only
            # species with a real H-H bond is molecular H2 (0.74 A), which is
            # not part of any framework and would reach a fragment only as a
            # guest - and discrete guests are stripped before fragmentation.
            # A short H...H is therefore always the crystal's own geometry:
            # idealised CoRE-COF models draw overlapping C-H/N-H hydrogens,
            # 130 pairs closer than 0.9 A across 18 of the 884 structures,
            # down to 0.051 A in 1210 - and in every one of those 130 pairs
            # both hydrogens carry their own heavy-atom neighbour within
            # 1.3 A, so not one is an H2. Reading them as a bond made those
            # hydrogens look two-coordinate: 525 reported 24 over-coordinated
            # H purely because its parent CIF places two H 0.684 A apart.
            # Excluded: this changes nothing about H bonded to a heavy atom,
            # and nothing about metal-H, which is already refused below.
            return False
        if s1 in self.METALS or s2 in self.METALS:
            # Mirror MOFFragmenter's metal-bond convention: a metal-carbon or
            # metal-hydrogen contact this close is coincidental proximity, not
            # a coordination bond; coordination bonds to
            # N/O/S/etc. run longer than a covalent-radius sum would allow.
            if "C" in (s1, s2) or "H" in (s1, s2):
                return False
            return dist < 2.6
        cutoff = 1.25 * (self._rad(s1) + self._rad(s2))
        cutoff = min(2.2, max(1.1, cutoff))
        return dist <= cutoff

    # ------------------------------------------------------------------
    # Parent pre-scan
    # ------------------------------------------------------------------
    # A deposited model that is already broken cannot yield a valid fragment,
    # and the damage is silently inherited: 1106's three-coordinate oxygen
    # reaches every fragment cut from it, and 284's superimposed sites become
    # carbons with five and six bonds. Rejecting the PARENT is both cheaper
    # and more honest than quarantining each fragment afterwards.
    #
    # Thresholds are set from the 884-structure HCNO collection, not chosen
    # a priori.
    _PRESCAN_MIN_NONBONDED = 0.90   # two atoms this close are superimposed sites
    _PRESCAN_MAX_CC = 1.80          # a real C-C never exceeds ~1.65 A
    _PRESCAN_VALENCE = {"H": 1, "B": 3, "C": 4, "N": 3, "O": 2, "F": 1,
                        "Si": 4, "P": 3, "S": 2, "Cl": 1, "Br": 1, "I": 1}

    def prescan_parent(self, struct, max_report=6):
        """Return a list of (rule, detail) defects in the PARENT structure.

        An empty list means the parent is fit to fragment. Bond perception is
        this class's own `is_valid_bond`, so the pre-scan and the fragmenter
        can never disagree about what is bonded.

        The rules reject only geometry that no chemistry can produce:

        1. `close-contact`  - two atoms closer than 0.90 A that are NOT bonded.
           Below that there is no bond between any pair of elements here, so
           the pair is a superimposed site. This is deliberately the same 0.90
           floor the fragment-level contact check uses.
        2. `over-coordinated` - more sigma bonds than the element permits. A
           nitrogen with four CARBON neighbours all at 1.40-1.60 A is exempt:
           that is a real quaternary ammonium (1062, 165, 671-674), and the
           only consequence is that its fragments are cationic.
        3. `isolated-atom`  - an atom with no bond at all. Always a stray H in
           this collection; pore solvent is a molecule, so it is not caught.
        4. `bare-carbon`    - a carbon with at most one heavy neighbour and no
           hydrogen, i.e. three unexplained valences: atoms are missing.
        5. `stretched-CC`   - a C-C longer than 1.80 A that perception still
           calls a bond. A single C-C tops out near 1.65 A even when strained.
        6. `peroxide-OO`    - an O-O bond. Peroxides do not occur in these
           frameworks; in 1106/1107 the depositor's own bond list carries the
           O-O together with an oxygen holding three bonds. N-N is NOT tested,
           because azine, azo and hydrazone linkages are legitimate.

        Deliberately NOT a rule: an odd electron count in the cell. It flags 25
        structures, only 6 of which any other rule catches, and a radical
        framework is a chemistry question rather than a modelling error.
        """
        struct = _merge_symmetry_duplicates(struct)
        sym = [site.specie.symbol for site in struct]
        n = len(sym)
        if n == 0:
            return [("empty", "structure has no sites")]
        try:
            nbrs = struct.get_all_neighbors(3.0)
        except Exception as exc:                      # pragma: no cover
            return [("prescan-failed", f"neighbour search failed: {exc}")]

        deg = [0] * n
        heavy_deg = [0] * n
        h_count = [0] * n
        bonded = [[] for _ in range(n)]
        close, stretched, peroxide = [], [], []

        for i in range(n):
            for nb in nbrs[i]:
                j = int(nb.index)
                if j < i:
                    continue
                d = float(nb.nn_distance)
                a, b = sym[i], sym[j]
                if self.is_valid_bond(a, b, d):
                    deg[i] += 1
                    deg[j] += 1
                    bonded[i].append((j, d))
                    bonded[j].append((i, d))
                    if b == "H":
                        h_count[i] += 1
                    else:
                        heavy_deg[i] += 1
                    if a == "H":
                        h_count[j] += 1
                    else:
                        heavy_deg[j] += 1
                    if a == "C" and b == "C" and d > self._PRESCAN_MAX_CC:
                        stretched.append((i, j, d))
                    elif a == "O" and b == "O":
                        peroxide.append((i, j, d))
                elif d < self._PRESCAN_MIN_NONBONDED:
                    close.append((i, j, d))

        def _quaternary_ammonium(idx):
            if sym[idx] != "N" or deg[idx] != 4:
                return False
            return all(sym[j] == "C" and 1.40 < d < 1.60 for j, d in bonded[idx])

        over = [
            (i, sym[i], deg[i]) for i in range(n)
            if sym[i] in self._PRESCAN_VALENCE
            and deg[i] > self._PRESCAN_VALENCE[sym[i]]
            and not _quaternary_ammonium(i)
        ]
        isolated = [i for i in range(n) if deg[i] == 0]
        bare_c = [
            i for i in range(n)
            if sym[i] == "C" and heavy_deg[i] <= 1 and h_count[i] == 0
        ]

        def _fmt_pairs(pairs):
            return ", ".join(
                f"{sym[i]}{i}-{sym[j]}{j} {d:.3f}A" for i, j, d in pairs[:max_report]
            ) + (f" (+{len(pairs) - max_report} more)" if len(pairs) > max_report else "")

        def _fmt_atoms(items):
            return ", ".join(str(x) for x in items[:max_report]) + (
                f" (+{len(items) - max_report} more)" if len(items) > max_report else "")

        violations = []
        if close:
            violations.append(("close-contact",
                               f"{len(close)} non-bonded pair(s) under "
                               f"{self._PRESCAN_MIN_NONBONDED:.2f} A: {_fmt_pairs(close)}"))
        if over:
            violations.append(("over-coordinated",
                               f"{len(over)} atom(s) beyond valence: "
                               + _fmt_atoms([f"{e}{i} has {d} bonds" for i, e, d in over])))
        if isolated:
            violations.append(("isolated-atom",
                               f"{len(isolated)} atom(s) with no bond: "
                               + _fmt_atoms([f"{sym[i]}{i}" for i in isolated])))
        if bare_c:
            violations.append(("bare-carbon",
                               f"{len(bare_c)} carbon(s) with <=1 heavy neighbour and no H: "
                               + _fmt_atoms([f"C{i}" for i in bare_c])))
        if stretched:
            violations.append(("stretched-CC",
                               f"{len(stretched)} C-C bond(s) over "
                               f"{self._PRESCAN_MAX_CC:.2f} A: {_fmt_pairs(stretched)}"))
        if peroxide:
            violations.append(("peroxide-OO",
                               f"{len(peroxide)} O-O bond(s): {_fmt_pairs(peroxide)}"))
        return violations

    @staticmethod
    def _chemical_identity_key(species, coords, decimals=1, include_h=False):
        """COF duplicate key: heavy-atom formula PLUS bond-graph topology.

        The inherited MOF key is the heavy-atom formula alone. For COFs that is
        far too coarse - distinct frameworks routinely share a formula, and the
        colliding fragment is then silently dropped as a "duplicate". On a
        100-structure HCNO sample this discarded the normal fragment of 14
        structures; 612.cif survived only as a single linker, with no normal,
        no min and no node, purely because its C48H36N12 fragment collided with
        an unrelated framework of the same formula.

        Raw geometry cannot serve as the key (lattice differences between CIF
        files shift every interatomic distance), which is why the MOF key
        avoids it. Connectivity can: this adds an element-labelled
        Weisfeiler-Lehman hash of the heavy-atom bond graph, which is invariant
        to coordinate noise but differs whenever the topology differs.

        `include_h=True` is the key the collection uses ACROSS structures. The
        formula then counts H, and every heavy atom is labelled with how many
        H it carries, so two fragments match only if they are the same
        molecule with the hydrogens in the same places. Without it, two parents
        whose skeletons agree but whose H do not - 429 (C98H61N8) and 430
        (C98H64N8), 637 (C36H28N12O12) and 638 (C36H18N12O12) - collapsed to
        one, and which survived depended on worker finishing order. The
        default (heavy atoms only) is kept for de-duplicating repeated blocks
        WITHIN one structure, before capping.
        """
        species = [str(sp) for sp in species]
        heavy = [(i, sp) for i, sp in enumerate(species) if sp != "H"]
        if not heavy:
            return (("H", len(species)),)
        counts = tuple(sorted(
            (sp, sum(1 for _, s in heavy if s == sp)) for sp in {s for _, s in heavy}
        ))
        h_on = [0] * len(heavy)
        if include_h:
            counts = counts + (("H", sum(1 for sp in species if sp == "H")),)
            # Each H belongs to its nearest heavy atom (within 1.3 A).
            hpos = [np.array(coords[i], dtype=float)
                    for i, sp in enumerate(species) if sp == "H"]
            if hpos:
                hv = np.array([np.array(coords[i], dtype=float) for i, _ in heavy])
                for hp in hpos:
                    d = np.linalg.norm(hv - hp, axis=1)
                    k = int(np.argmin(d))
                    if float(d[k]) <= 1.3:
                        h_on[k] += 1
        try:
            import networkx as nx
            pts = [np.array(coords[i], dtype=float) for i, _ in heavy]
            g = nx.Graph()
            for k, (_, sp) in enumerate(heavy):
                g.add_node(k, specie=f"{sp}H{h_on[k]}" if include_h else sp)
            for a in range(len(heavy)):
                for b in range(a + 1, len(heavy)):
                    sa, sb = heavy[a][1], heavy[b][1]
                    if sa in COFFragmenter.METALS or sb in COFFragmenter.METALS:
                        # Same metal-bond convention as is_valid_bond: a bare
                        # covalent-radius sum misses real M-N/M-O coordination
                        # bonds (e.g. Zn-N ~2.0 A), which would otherwise cut a
                        # metallo-COF's macrocycle metal out of its own
                        # topology hash.
                        if sa == "C" or sb == "C":
                            continue
                        cutoff = 2.6
                    else:
                        cutoff = min(2.2, max(1.1, 1.25 * (
                            COFFragmenter.COV_RAD.get(sa, 0.77)
                            + COFFragmenter.COV_RAD.get(sb, 0.77)
                        )))
                    if float(np.linalg.norm(pts[a] - pts[b])) <= cutoff:
                        g.add_edge(a, b)
            topo = nx.weisfeiler_lehman_graph_hash(g, node_attr="specie")
        except Exception:
            topo = ""
        return (counts, topo)

    # Upper bond-length bound (A) for treating a heavy-heavy bond as a double
    # bond. Chosen to sit clearly below the corresponding aromatic/single
    # lengths: C=N 1.28 vs aromatic C-N 1.38; C=O 1.21 vs C-O 1.36/1.43;
    # C=C 1.33 vs aromatic C-C 1.39; N=N 1.25 vs N-N 1.40.
    _DOUBLE_BOND_MAX = {
        # C=N up to 1.36 so that ring-type C=N (pyridine/triazine, 1.34-1.35)
        # counts as double while aniline/amine C-N (1.38-1.47) stays single.
        ("C", "N"): 1.36,
        ("C", "O"): 1.30,
        ("C", "C"): 1.35,
        ("N", "N"): 1.30,
        ("N", "O"): 1.30,
    }

    # Triple bonds: a nitrile nitrogen (C#N, 1.16 A) already has its full
    # valence from that one bond and must receive NO capping hydrogen at all.
    _TRIPLE_BOND_MAX = {
        ("C", "N"): 1.20,
        ("C", "C"): 1.24,
    }

    @classmethod
    def _terminal_bond_order(cls, sp_a, sp_b, dist, scale=1.0):
        """Bond order (1, 2 or 3) of a single heavy-heavy bond, from its length.

        Only used at terminal cut sites, where the atom has exactly one heavy
        neighbour and the number of capping H depends on that bond's order.

        `scale` rescales the measured length to the structure's own geometry.
        Several CoRE-COF entries are idealised models whose bonds are uniformly
        short - 662's aromatic C-C sit at 1.33 A against the usual 1.39 - and
        read against a fixed table every bond in them looks double. A pyrazine
        nitrogen then came back as -NH instead of the -NH2 its amine precursor
        calls for.
        """
        if scale and scale > 0:
            dist = dist / scale
        for order, table in ((3, cls._TRIPLE_BOND_MAX), (2, cls._DOUBLE_BOND_MAX)):
            cutoff = table.get((sp_a, sp_b), table.get((sp_b, sp_a)))
            if cutoff is not None and dist <= cutoff:
                return order
        return 1

    def _length_scale(self):
        """How this structure's aromatic C-C compares with a real one (1.39 A).

        Measured once per parent from the median C-C bond, clamped so a badly
        mixed structure cannot move the thresholds far, and 1.0 whenever there
        is nothing to measure - so a normally refined structure is unaffected.
        """
        cached = getattr(self, "_length_scale_value", None)
        if cached is not None:
            return cached
        struct = getattr(self, "_parent_struct", None)
        scale = 1.0
        if struct is not None:
            try:
                def _sym(site):
                    try:
                        return site.specie.symbol
                    except Exception:
                        return max(site.species.items(), key=lambda kv: kv[1])[0].symbol
                # Conjugated C-C only: an sp3 chain at 1.54 A would drag the
                # median up and shift every threshold for a structure that has
                # nothing wrong with it.
                lengths = []
                for i, site in enumerate(struct):
                    if _sym(site) != "C":
                        continue
                    for nb in struct.get_neighbors(site, 1.8):
                        if _sym(nb) != "C" or int(nb.index) <= i:
                            continue
                        d = float(nb.nn_distance)
                        if d <= 1.46:
                            lengths.append(d)
                if len(lengths) >= 6:
                    ratio = float(np.median(lengths)) / 1.39
                    # Only a structure that is plainly off its own scale gets
                    # rescaled; ordinary refinement scatter is left alone, so
                    # nothing changes for a normally refined COF.
                    if abs(ratio - 1.0) >= 0.03:
                        scale = float(min(1.08, max(0.92, ratio)))
            except Exception:
                scale = 1.0
        self._length_scale_value = scale
        return scale

    def _find_stacked_partner(self, struct, species, coords, label="", cap_flags=None):
        """Find the operation that places the neighbouring layer on this
        fragment, returning ``(R, t)`` in Cartesian coordinates such that the
        second layer is ``R @ x + t``, or None when the fragment is not part of
        a stacked 2D COF.

        A pure lattice translation is tried first, so every AA (eclipsed) COF
        keeps exactly the behaviour it had before. Many layered COFs are not
        eclipsed, though: in 585.cif (space group P6_3/m) successive layers are
        related by the 6_3 SCREW AXIS, so the neighbour is rotated 60 degrees
        about the stacking axis and shifted by c/2. Its c parameter is 7.0 A -
        two layers per cell - so a translation-only rule sees no 2.5-5.0 A axis
        at all and silently produced a monomer. Searching the crystal's own
        symmetry operations covers screw axes and glides as well as
        translations, and each candidate still has to pass the same stacking
        checks.
        """
        heavy = np.array([c for sp, c in zip(species, coords) if sp != "H"], dtype=float)
        if len(heavy) < 5:
            return None
        pts = np.asarray([np.asarray(c, dtype=float) for c in coords])
        centroid_all = pts.mean(axis=0)
        # Capping hydrogens are this model's, not the material's. In the
        # crystal those positions carry the framework continuing on; in a
        # finite patch they are hydrogens sticking into the space the next
        # layer occupies. 1234 stacks at 3.82 A with a real closest contact of
        # 2.74 A, but its capping hydrogens meet at 1.35 A, and judging the
        # stacking on them refused the bilayer. Measure the contact on the
        # atoms the crystal actually has.
        if cap_flags is not None and len(cap_flags) == len(coords):
            probe_idx = [i for i in range(len(coords)) if not cap_flags[i]]
            if len(probe_idx) < 5:
                probe_idx = list(range(len(coords)))
        else:
            probe_idx = list(range(len(coords)))
        probe = np.arange(len(coords))[probe_idx]
        probe_centroid = pts[probe].mean(axis=0)
        hc = heavy.mean(axis=0)
        normal = np.linalg.svd(heavy - hc, full_matrices=False)[2][-1]
        lat = np.array(struct.lattice.matrix, dtype=float)
        # The layer above and the layer below are equally good partners, and
        # in an exactly symmetric stack nothing measured tells them apart -
        # float noise did (927's +c/-c, 635's mirror image). Treat values
        # within this tolerance as equal and settle such a tie on a fixed
        # side: BELOW, i.e. against the lattice vector closest to the normal
        # (the SVD normal's own sign is arbitrary). Below is the side the old
        # enumeration order mostly landed on; preferring above moved 805 of
        # 1808 frames by one interlayer step, below moves 18.
        tie_tol = 0.01
        k_up = max(
            range(3),
            key=lambda k: round(abs(float(np.dot(lat[k] / np.linalg.norm(lat[k]),
                                                 normal))), 3),
        )
        up = lat[k_up]

        def side_of(vec):
            """0 (preferred) for the layer below (against `up`), 1 above."""
            return 0 if float(np.dot(vec, up)) < 0 else 1

        def lattice_reduce(shift):
            """Slide a displacement LATERALLY by lattice vectors so the copy sits
            over the fragment, while keeping it one layer away.

            Minimising the total length instead would be wrong: a pure lattice
            translation along the stacking axis would collapse straight back to
            zero, and no dimer would ever be built.
            """
            best = None
            best_key = None
            for ia in (-1, 0, 1):
                for ib in (-1, 0, 1):
                    for ic in (-1, 0, 1):
                        cand = shift + ia * lat[0] + ib * lat[1] + ic * lat[2]
                        sep = abs(float(np.dot(cand, normal)))
                        if not (2.5 <= sep <= 5.0):
                            continue
                        lateral = float(
                            np.linalg.norm(cand - np.dot(cand, normal) * normal)
                        )
                        key = (lateral, sep, side_of(cand))
                        if best_key is None or _tol_less(key, best_key, tie_tol):
                            best_key, best = key, cand
            return shift if best is None else best

        def rotation_angle(R):
            return float(np.degrees(np.arccos(np.clip((np.trace(R) - 1.0) / 2.0, -1.0, 1.0))))

        _crystal_contact_cache = {}

        def crystal_contact(delta):
            """Closest contact the CRYSTAL itself makes across this interlayer
            shift, counting in-plane images.

            A flat 2.4 A floor on the dimer's closest contact assumes any
            tighter approach is an artefact of duplicating a finite patch. It
            is not always: 131 stacks at 3.60 A with aliphatic hydrogens
            reaching 0.9 A out of the layer, so the crystal's own layers touch
            at 1.86 A. Refusing the dimer there does not avoid a clash, it just
            refuses to model the material. So the floor only applies to
            contacts the crystal does not already have.
            """
            key = tuple(np.round(delta, 3))
            if key in _crystal_contact_cache:
                return _crystal_contact_cache[key]
            try:
                base = np.asarray(struct.cart_coords, dtype=float)
                # In-plane images only: the shift itself carries the stacking.
                axes = sorted(
                    range(3),
                    key=lambda k: round(abs(float(np.dot(lat[k] / np.linalg.norm(lat[k]),
                                                         normal))), 3),
                )[:2]
                images = []
                for ia in (-1, 0, 1):
                    for ib in (-1, 0, 1):
                        images.append(base + ia * lat[axes[0]] + ib * lat[axes[1]])
                other = np.vstack(images) + delta
                dmat = np.linalg.norm(base[:, None, :] - other[None, :, :], axis=-1)
                # Only NON-BONDED approaches count. A short axis along which
                # the framework is covalently bonded is not a stacking axis at
                # all - its "layers" touch at a bond length - and duplicating
                # across it would copy material that is already connected.
                syms = [
                    (sp.specie.symbol if hasattr(sp, "specie")
                     else max(sp.species.items(), key=lambda kv: kv[1])[0].symbol)
                    for sp in struct
                ]
                other_syms = syms * (len(other) // len(base))
                order = np.argsort(dmat, axis=None)
                i0, j0 = np.unravel_index(order[0], dmat.shape)
                if self.is_valid_bond(syms[i0], other_syms[j0], float(dmat[i0, j0])):
                    # The framework is BONDED across this shift, so it is not a
                    # stacking direction at all and the copy would duplicate
                    # material that is already connected. No allowance.
                    _crystal_contact_cache[key] = 0.0
                    return 0.0
                best = float(dmat[i0, j0])
                # Sites that land (almost) ON each other across this shift
                # mean it maps the crystal onto itself: there is no contact to
                # match, same as the bonded case above. Which coincident pair
                # argsort reported first was noise - a bonded pair gave 0 and
                # a rejection, an H-H pair (never "bonded" in a COF) gave
                # ~1e-7 and an acceptance, so 413 stacked on some CPUs.
                if best < 0.5:
                    best = 0.0
            except Exception:
                best = 0.0
            _crystal_contact_cache[key] = best
            return best

        def evaluate(R, t, local=False):
            """Score one candidate. `local=True` means the rotation is applied
            about the transformed block's OWN centroid, so the same operation
            can later be re-applied to the node and linker blocks, which have
            different centroids from the assembled fragment."""
            if local:
                moved = (pts - centroid_all) @ R.T + centroid_all + t
            else:
                moved = pts @ R.T + t
            # Measure the shift on the crystal's own atoms. Under an improper
            # operation (635: a 90-degree rotoinversion) the copy's height
            # depends on where the centroid sits relative to the mirror plane,
            # and with the capping hydrogens counted, rotating one cap by a
            # few hundredths of an angstrom put the layer above or below.
            raw = moved[probe].mean(axis=0) - probe_centroid
            delta = lattice_reduce(raw)
            t_fixed = t + (delta - raw)
            if local:
                moved = (pts - centroid_all) @ R.T + centroid_all + t_fixed
            else:
                moved = pts @ R.T + t_fixed
            sep = float(abs(np.dot(delta, normal)))
            lateral = float(np.linalg.norm(delta - np.dot(delta, normal) * normal))
            if not (2.5 <= sep <= 5.0):
                return None
            # The copy must sit ON the fragment, not beside it.
            if lateral > 2.0:
                return None
            contact = float(
                np.linalg.norm(pts[probe][:, None, :] - moved[probe][None, :, :],
                               axis=-1).min()
            )
            if contact < 2.4:
                # Below the usual bar, accept only what the crystal itself
                # already does across this same shift.
                allowed = crystal_contact(delta)
                if allowed <= 0.0 or contact < allowed - 0.05:
                    return None
            # Prefer, in order: the closest layer, then the SMALLEST rotation -
            # the primitive screw is the true adjacent-layer relationship, and
            # without this tie-break different fragments of one structure can
            # pick different equivalent operations - then the roomiest contact.
            return (float(np.linalg.norm(delta)), rotation_angle(R), -contact,
                    R, t_fixed, sep, lateral, local, side_of(delta))

        candidates = []
        eye = np.eye(3)
        # 1) pure lattice translations (AA / eclipsed stacking)
        for axis in range(3):
            for sign in (1.0, -1.0):
                got = evaluate(eye, sign * lat[axis])
                if got:
                    candidates.append(got)
        # 2) crystal symmetry operations (AB / screw / glide stacking)
        if not candidates:
            try:
                from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
                ops = SpacegroupAnalyzer(struct, symprec=0.1).get_symmetry_operations()
            except Exception:
                ops = []
            minv = np.linalg.inv(lat.T)
            for op in ops:
                Rf = np.array(op.rotation_matrix, dtype=float)
                tf = np.array(op.translation_vector, dtype=float)
                R = lat.T @ Rf @ minv
                t = tf @ lat
                if np.allclose(R, eye) and np.allclose(t, 0.0):
                    continue
                got = evaluate(R, t)
                if got:
                    candidates.append(got)
        # 3) Staggered (AB) stacking where the fragment does not sit on the
        # symmetry axis. In 585.cif the 6_3 screw relates the layers correctly
        # - 3.50 A apart, rotated 60 degrees - but the axis runs through a pore
        # rather than through the node this fragment is built around, so the
        # crystallographic image of the fragment lands ~19 A to the side and
        # layer 2's node sits over layer 1's pore. The interlayer ENVIRONMENT is
        # still "the same motif, rotated, 3.5 A above", so reproduce it locally:
        # apply the crystal's own rotation angle about the axis through this
        # fragment's centroid. The result is a faithful model of the AB contact
        # geometry rather than a crystallographic overlay, and it still has to
        # pass the contact test below.
        if not candidates:
            try:
                from pymatgen.symmetry.analyzer import SpacegroupAnalyzer
                ops = SpacegroupAnalyzer(struct, symprec=0.1).get_symmetry_operations()
            except Exception:
                ops = []
            minv = np.linalg.inv(lat.T)
            for op in ops:
                R = lat.T @ np.array(op.rotation_matrix, dtype=float) @ minv
                t = np.array(op.translation_vector, dtype=float) @ lat
                if np.linalg.det(R) < 0:
                    continue
                # rotation must be about the stacking axis
                if not np.allclose(R @ normal, normal, atol=1e-3):
                    continue
                if np.allclose(R, eye):
                    continue
                sep = float(abs(np.dot(t, normal)))
                if not (2.5 <= sep <= 5.0):
                    continue
                for sign in (1.0, -1.0):
                    got = evaluate(R, sign * sep * normal, local=True)
                    if got:
                        candidates.append(got)

        if not candidates:
            return None
        # Rank with a tolerance (0.01 A, 0.5 degree), never on raw floats. The
        # layer above (+c) and the layer below (-c) are equally good partners
        # whose |shift| agrees only to rounding noise, so on raw floats the
        # choice between them changed with the CPU (1112's node), and
        # rounding alone still split values that straddle a rounding step.
        # A remaining tie goes to the layer below, then to enumeration order.
        pool = candidates
        for f, tol in ((lambda x: x[0], tie_tol), (lambda x: x[1], 0.5),
                       (lambda x: x[2], tie_tol), (lambda x: x[8], 0)):
            lo = min(f(x) for x in pool)
            pool = [x for x in pool if f(x) <= lo + tol]
        _, angle, neg_contact, R, t, sep, lateral, local, _side = pool[0]
        # Remember how close this stacking actually is, so the node and linker
        # blocks are judged against the same bar as the assembled fragment
        # rather than a flat 2.4 A they can never meet in a structure whose own
        # layers touch more closely than that.
        self._partner_contact = -neg_contact
        if np.allclose(R, eye):
            kind = "lattice translation"
        else:
            kind = f"{angle:.0f}-degree rotation" + (" about the fragment axis" if local else " (crystal symmetry)")
        print(
            f"  -> COF layered dimer{label}: second layer placed by {kind} "
            f"(interlayer separation {sep:.2f} A, lateral offset {lateral:.2f} A, "
            f"closest contact {-neg_contact:.2f} A)."
        )
        # Return every operation in BLOCK-LOCAL form: rotate about the block's
        # own centroid and translate by the net displacement this operation
        # produces. For the fragment the op was fitted to that is algebraically
        # identical to R @ x + t (verified to 1e-15), so the assembled dimer is
        # unchanged - but it is the only form that survives being re-applied to
        # the node and linker blocks, whose centroids sit elsewhere in the cell.
        #
        # 481 is the case in point. Its partner is a 90-degree crystal symmetry
        # operation carrying |t| = 30.24 A; about the origin that nets to a
        # 3.54 A interlayer shift for the fragment, but applied verbatim to the
        # helper blocks it threw the two halves 30 A (node) and 45 A (linker)
        # apart. A `local` op was already converted this way - that fix simply
        # never reached the crystal-symmetry branch.
        if not local:
            c_ref = np.asarray(
                [np.asarray(c, dtype=float) for c in coords]
            ).mean(axis=0)
            t = R @ c_ref + t - c_ref
            local = True
        return R, t, local

    def _report_linkage_recognition(self, result, cif_path):
        """Say out loud when no linkage chemistry was recognised.

        The cleavage rules are enumerated by hand (boroxine, imine, oxazole,
        dioxin, vinylene, biaryl). A COF whose linkage is not among them has
        NOTHING severed: `fragment()` then returns the structure's connected
        components - often still-periodic networks - which look like building
        blocks but are not, and the caller quietly drops to its crudest
        fallback path. That failure is invisible in the output: the run exits
        0 and writes plausible-looking files.

        704.cif (vinylene) and 463.cif (biaryl) both reached the user this way
        and were caught only by eye, so make it greppable instead. Printed once
        per structure; `extract` runs several times per CIF.
        """
        n_cut = getattr(result, "n_cut_bonds", None)
        if n_cut is None:
            return
        stem = Path(cif_path).stem
        # Remember whether any linkage rule fired: a terminal heteroatom in a
        # block that came out of a real cleavage is put there on purpose (the
        # carry-over convention), and must not be mistaken for a ring atom the
        # boundary sliced through.
        self._had_linkage_cuts = bool(n_cut)
        seen = getattr(self, "_linkage_warned", None)
        if seen is None:
            seen = self._linkage_warned = set()
        if stem in seen:
            return
        seen.add(stem)
        if n_cut == 0:
            print(
                f"  !! UniFrag COF WARNING [{stem}]: no known linkage chemistry "
                f"recognised (0 bonds severed). The building blocks below are "
                f"connected components, not real node/linker units, and this "
                f"structure will fall back to a much cruder path. Its linkage "
                f"type is probably missing from the cleavage rules."
            )
        else:
            kinds = ", ".join(getattr(result, "linkage_types", []) or ["unknown"])
            print(f"  -> COF linkages recognised: {n_cut} bonds severed ({kinds}).")

    @staticmethod
    def _apply_partner_op(partner, block_coords):
        """Place the second layer of a stacked dimer for one block of atoms.

        A `local` operation rotates about the block's OWN centroid, so it can be
        re-applied correctly to the node and linker blocks, whose centroids
        differ from the assembled fragment's.
        """
        R, t, local = partner
        pts = np.asarray([np.asarray(c, dtype=float) for c in block_coords])
        if local:
            centre = pts.mean(axis=0)
            moved = (pts - centre) @ R.T + centre + t
        else:
            moved = pts @ R.T + t
        return [row for row in moved]

    @staticmethod
    def _dimerize_block(partner, sp, co, label="", floor=2.4):
        """Stack a second layer onto ONE building block, or leave it a monomer.

        The assembled fragment is only dimerised after passing a measured
        contact test, but the node and linker blocks were duplicated with no
        such check. Re-applying 481's partner operation to its linker puts the
        two halves 1.7 A apart - a clash, and useless for QM. A monomer is the
        honest answer when the stacked copy will not fit.
        """
        moved = COFFragmenter._apply_partner_op(partner, co)
        a = np.asarray([np.asarray(c, dtype=float) for c in co])
        b = np.asarray([np.asarray(c, dtype=float) for c in moved])
        contact = float(
            np.min(np.linalg.norm(a[:, None, :] - b[None, :, :], axis=-1))
        )
        # `floor` is the contact the assembled fragment was accepted at, and a
        # block's stacked copy often has that very same closest pair, so the
        # two numbers agree to rounding noise. Compare at 0.001 A: an equal
        # contact is an accepted contact on every CPU (131, 458, 522).
        if round(contact, 3) < round(floor, 3):
            print(f"  -> COF dimer skipped for '{label}': stacked copy would "
                  f"clash at {contact:.2f} A (< {floor:.2f}); emitting the monomer.")
            return list(sp), [np.asarray(c, dtype=float) for c in co]
        return list(sp) + list(sp), [np.asarray(c, dtype=float) for c in co] + moved

    def _is_stackable_layer(self, species, coords, layer_vec, label=""):
        """True when a fragment is a flat sheet lying perpendicular to
        `layer_vec`, and so may be duplicated along it to form a stacked dimer.

        A short lattice axis on its own does not prove a stacked 2D COF. A
        corrugated or interpenetrated framework can have a short repeat while
        its atoms span that whole repeat; translating such a fragment by the
        axis drops atoms onto neighbouring-cell positions and manufactures
        1.2-2.0 A contacts in exactly the interlayer region the dimer exists to
        represent. Measured over a 100-structure HCNO sample, 48 of the 63
        clashing dimer frames were of this kind.
        """
        heavy = np.array(
            [c for sp, c in zip(species, coords) if sp != "H"], dtype=float
        )
        if len(heavy) < 5:
            return False
        lv_vec = np.asarray(layer_vec, dtype=float)
        lv = float(np.linalg.norm(lv_vec))
        if lv < 1e-8:
            return False
        centroid = heavy.mean(axis=0)
        normal = np.linalg.svd(heavy - centroid, full_matrices=False)[2][-1]
        flatness = float(np.abs((heavy - centroid) @ normal).max())
        align = abs(float(np.dot(normal, lv_vec / lv)))

        # Corrugation is judged RELATIVE to the stacking distance, not against a
        # fixed length. A real layered COF can still have its aryl rings twisted
        # out of the mean plane by a few tenths of an Angstrom (543.cif twists
        # by 0.5 A over a 3.58 A repeat and is unambiguously a stacked 2D COF),
        # whereas a corrugated framework such as 760.cif spans 2.5 A of its
        # 3.56 A repeat. An absolute 0.5 A cutoff cannot tell those apart.
        if align < 0.8 or flatness > max(0.6, 0.30 * lv):
            print(
                f"  -> COF layered dimer skipped{label}: fragment is not a flat "
                f"sheet perpendicular to the stacking axis "
                f"(corrugation = {flatness:.2f} A over a {lv:.2f} A repeat, "
                f"alignment = {align:.2f})."
            )
            return False

        # Final arbiter: actually place the second layer and measure. The point
        # of the geometric tests above is to predict a clash, so check the
        # prediction directly rather than trusting the proxy - this also catches
        # cases where the mean plane is fine but some substituent still collides.
        pts = np.asarray([np.asarray(c, dtype=float) for c in coords])
        shifted = pts + lv_vec
        contact = float(np.linalg.norm(pts[:, None, :] - shifted[None, :, :], axis=-1).min())
        if contact < 2.4:
            print(
                f"  -> COF layered dimer skipped{label}: second layer would "
                f"clash (closest interlayer contact {contact:.2f} A over a "
                f"{lv:.2f} A repeat)."
            )
            return False
        return True

    _prefer_h_addition_for_parity = True
    # Every odd-electron COF fragment measured on CoRE-COF is neutral CHNO with
    # h + n odd, so exactly one hydrogen repairs it. The base filter could not
    # place that hydrogen anywhere: carbon was not eligible at all (which leaves
    # a pure C/H fragment with no route whatsoever), any atom already carrying
    # an H was skipped, and O/N needed an exact heavy-neighbour count. Carbon is
    # added here and the geometric filter dropped; _can_accept_extra_h still
    # gates every site on real spare valence, so nothing becomes over-valent.
    _parity_add_eligible_elements = ("O", "N", "C")
    _parity_strict_add_geometry = False
    _parity_add_validate = True
    _oh_azimuth_search = True
    # When no site can take the parity hydrogen with real clearance, leave the
    # fragment open-shell and let the quarantine hold it. Forcing the hydrogen
    # in regardless put one 0.94 A from a carbon in 232's node: a fragment that
    # is visibly wrong is worse than one the quarantine keeps out of the
    # collection.
    _parity_add_allow_unvalidated = False

    def _can_accept_extra_h(self, idx, species, coords):
        """COF-only: only let an atom take another H if bond order leaves room.

        Connectivity alone is not enough: a reconnected imine junction
        (Ar-CH=N-Ar) has two heavy neighbours and no hydrogen, so it looks
        eligible, but its C=N already consumes two of nitrogen's three
        valences and adding an H there would make an iminium cation.
        """
        target = {"C": 4, "N": 3, "O": 2}.get(species[idx])
        if target is None:
            return False
        if self._local_valence_used(idx, species, coords) >= target:
            return False
        # Parent-aware veto: global electron-count parity is not a per-atom
        # signal, and the bond-order check above can be fooled by an atom
        # that was never cut at all - e.g. a pyridine/triazine ring
        # nitrogen's two aromatic bonds score under 3 exactly like a severed
        # amine nitrogen's one bond does, so the parity repair would add a
        # spurious H there just to balance the fragment's total electron
        # count. Refuse whenever this atom's real degree in the periodic
        # parent already equals its degree in the current fragment: nothing
        # was severed here, so it is not a legitimate parity-repair site.
        local_degree = self._fragment_heavy_degree(idx, species, coords)
        real_degree = self._real_parent_heavy_degree(coords[idx])
        if real_degree is not None and real_degree <= local_degree:
            return False
        # A second veto used to sit here, comparing the hydrogens already
        # present against the SEVERED bonds' valence plus the parent's native
        # H. It was removed: its clamp assumed the retained bond was worth a
        # single valence, so on a site retaining a double bond it permitted
        # one hydrogen too many, and together with the veto above it left
        # some fragments with no legal repair site at all (795 lost every
        # fragment it produces to quarantine). The bond-order check at the
        # top of this method already refuses a saturated atom, and it reads
        # the retained bond directly rather than inferring it.
        return True

    def _can_remove_cap_h(self, h_idx, species, coords):
        """COF-only: refuse to strip a capping H its own atom still needs.

        Global electron-count parity says nothing about WHICH cap is safe to
        remove, so without this the highest-scoring candidate can be a
        genuinely-cut site's only hydrogen - an aldimine Ar-CH=NH nitrogen
        stripped back to the nitrene the capper exists to avoid, purely to
        balance the fragment's total electron count somewhere else.

        The test is the atom's own valence, not a degree special case: a
        hydrogen may go only while the atom would still carry at least as
        many as its retained bonds leave room for. An earlier version keyed
        on `real_parent_degree - fragment_degree == 1 and h_count == 1`,
        which protects a single-cut site but says nothing about a site that
        lost two bonds and needs both its hydrogens.
        """
        target_of = {"C": 4, "N": 3, "O": 2}
        h_pos = np.asarray(coords[h_idx], dtype=float)
        parent_idx, best_d = None, 1.5
        for j, spj in enumerate(species):
            if spj == "H" or j == h_idx:
                continue
            d = float(np.linalg.norm(np.asarray(coords[j], dtype=float) - h_pos))
            if d < best_d:
                best_d, parent_idx = d, j
        if parent_idx is None:
            return True
        target = target_of.get(species[parent_idx])
        if target is None:
            return True
        if (species[parent_idx] in ("N", "O")
                and self._is_parent_cut_sigma_site(parent_idx, species, coords)):
            return False
        p_pos = np.asarray(coords[parent_idx], dtype=float)
        h_count = sum(
            1 for j, spj in enumerate(species)
            if spj == "H" and float(np.linalg.norm(np.asarray(coords[j], dtype=float) - p_pos)) < 1.3
        )
        # Valence the heavy bonds already consume, so the rest is what the
        # hydrogens are there to fill.
        heavy_used = self._local_valence_used(parent_idx, species, coords) - h_count
        needed = max(0, target - heavy_used)
        return h_count > needed

    def _parent_cut_deficit(self, idx, species, coords, local_heavy_degree):
        """COF-only: how many capping H a terminal O/N site in
        `_cap_open_oxygens` needs - the valence its retained bond leaves
        unfilled, not a difference of heavy-atom degrees.

        Degree cannot answer this. It cannot tell 1050's carbonyl oxygen
        (C=O 1.20 A, already complete) from 1049's hydroxyl oxygen whose
        hydrogen the deposition simply omitted (C-O 1.34 A, one short):
        both have parent degree 1 and fragment degree 1, so a
        degree-difference rule skips both and 1049's six hydroxyls came back
        as bare single-bonded oxygens. Nor does degree say how MANY hydrogens
        a cut site wants - a nitrogen left holding one single C-N bond needs
        two, and one left holding a C=N needs one.

        Valence answers both at once, and needs no parent lookup: a heavy
        atom's coordinates here ARE its parent coordinates (they are never
        moved after the initial unwrap), so the retained bond's length - and
        therefore its order - is the parent's own.
        """
        target = {"O": 2, "N": 3, "C": 4}.get(species[idx])
        if target is None:
            return None
        if species[idx] == "N":
            # Same parent reading as _cap_severed_double_bond_sites.
            heavy = self._heavy_neighbours(idx, species, coords)
            if len(heavy) == 1:
                order = self._parent_cut_n_retained_order(idx, heavy[0], species, coords)
                if order is not None:
                    pos = np.asarray(coords[idx], dtype=float)
                    n_h = sum(1 for j, sj in enumerate(species) if sj == "H" and self.is_valid_bond(
                        "N", "H", float(np.linalg.norm(pos - np.asarray(coords[j], dtype=float)))))
                    return max(0, target - order - n_h)
        return max(0, target - self._local_valence_used(idx, species, coords))

    # Valence at which an N/O is fully sigma-bonded. Used only to recognise a
    # parent atom whose every bond is single because it already has this many
    # neighbours.
    _SIGMA_FULL = {"N": 3, "O": 2}

    def _parent_sigma_neighbours(self, idx, species, coords):
        """COF-only: the bonded neighbours this N/O has in the periodic parent,
        as (symbol, position in the fragment's frame), or None.

        Only answered for an N or O that is sigma-complete in the parent
        (3 neighbours for N, 2 for O, hydrogens included). Such an atom cannot
        carry a double bond, so every bond it keeps is single whatever its
        length says, and the neighbours it has lost are exactly the ones to
        replace. Anything else - an imine N with two neighbours, a hydroxyl O
        whose H the deposition omitted, a quaternary N+ - returns None and is
        left to the length-based logic, whose answer it needs.

        The fragment frame is the parent's plus one lattice vector, because
        heavy atoms are never moved after the initial unwrap.
        """
        sp = species[idx]
        full = self._SIGMA_FULL.get(sp)
        struct = getattr(self, "_parent_struct", None)
        if full is None or struct is None:
            return None
        pos = np.asarray(coords[idx], dtype=float)
        pidx = self._parent_index_for_position(pos)
        if pidx is None:
            return None
        _fracs, syms = self._parent_frac_coords()
        if syms[pidx] != sp:
            return None
        shift = pos - np.asarray(struct[pidx].coords, dtype=float)
        out = []
        for nb in struct.get_neighbors(struct[pidx], 2.0):
            sym_j = syms[int(nb.index)]
            if self.is_valid_bond(sp, sym_j, float(nb.nn_distance)):
                out.append((sym_j, np.asarray(nb.coords, dtype=float) + shift))
        if len(out) != full:
            return None
        return out

    @staticmethod
    def _neighbour_present(sym, p, species, coords, tol=0.6):
        """Is there an atom of the same class (H or heavy) within `tol` of `p`?
        The class split matters: a capping H sits 0.4 A from the heavy atom it
        replaces, and must not make the lost neighbour look retained."""
        for j, spj in enumerate(species):
            if (spj == "H") != (sym == "H"):
                continue
            if float(np.linalg.norm(np.asarray(coords[j], dtype=float) - p)) < tol:
                return True
        return False

    def _parent_unfilled_sigma_sites(self, idx, species, coords):
        """COF-only: where a capping H is missing on an N/O the cut left short.

        `_cap_open_oxygens` skipped any N/O already carrying an H, and read the
        retained bond's order from its length. A secondary arylamine Ar-NH-R
        has its aryl C-N at 1.35 A - inside the 1.36 A C=N window - so once the
        R side was cut the atom scored 2 + 1 = 3 and looked saturated, leaving
        an N-H radical. 623FragCofMin carried four, 920FragCof six.

        The parent settles it: an N with three neighbours (two for O) has only
        single bonds, so the shortfall is simply parent neighbours minus the
        bonded atoms it has now. Returns one unit vector per missing hydrogen,
        pointing at where a lost neighbour sat, or None when the atom is not
        sigma-complete in the parent (the previous logic then decides). An
        empty list means the atom is whole, so the second pass over a capped
        fragment adds nothing.
        """
        nbs = self._parent_sigma_neighbours(idx, species, coords)
        if nbs is None:
            return None
        pos = np.asarray(coords[idx], dtype=float)
        sp = species[idx]
        have = sum(
            1 for j, spj in enumerate(species)
            if j != idx and self.is_valid_bond(sp, spj, float(np.linalg.norm(
                pos - np.asarray(coords[j], dtype=float))))
        )
        short = len(nbs) - have
        if short <= 0:
            return []
        # Heavy neighbours first: they are what a cut removes.
        lost = sorted(
            ((sym, p) for sym, p in nbs
             if not self._neighbour_present(sym, p, species, coords)),
            key=lambda sp_p: sp_p[0] == "H")
        vecs = []
        for _sym, p in lost[:short]:
            v = p - pos
            n = float(np.linalg.norm(v))
            if n > 1e-9:
                vecs.append(v / n)
        return vecs

    def _is_parent_cut_sigma_site(self, idx, species, coords):
        """COF-only: is this N/O a sigma-complete parent atom that lost a heavy
        neighbour to the cut? Its capping hydrogens then stand in for bonds the
        parent really has, and parity repair must not strip them."""
        nbs = self._parent_sigma_neighbours(idx, species, coords)
        if nbs is None:
            return False
        return any(sym != "H" and not self._neighbour_present(sym, p, species, coords)
                   for sym, p in nbs)

    def _parent_pi_graph(self):
        """COF-only, cached per parent: the periodic parent's non-metal bond
        graph (2.3 A neighbour list, is_valid_bond, H included), the non-metal
        atoms bonded to a metal, and per-atom caches for ring membership and
        pi partners. Indices are parent site indices."""
        struct = getattr(self, "_parent_struct", None)
        cached = getattr(self, "_parent_pi_cache", None)
        if cached is not None and cached[0] is struct:
            return cached[1]
        _fracs, syms = self._parent_frac_coords()
        adj = {i: set() for i, s in enumerate(syms) if s not in self.METALS}
        on_metal = set()
        centers, points, _images, dists = struct.get_neighbor_list(2.3)
        for i, j, d in zip(centers, points, dists):
            i, j = int(i), int(j)
            if i == j or not self.is_valid_bond(syms[i], syms[j], float(d)):
                continue
            if i in adj and j in adj:
                adj[i].add(j)
                adj[j].add(i)
            elif i in adj:
                on_metal.add(i)
        info = {"syms": syms, "adj": {i: sorted(v) for i, v in adj.items()},
                "on_metal": on_metal, "ring": {}, "pi": {}, "systems": None}
        self._parent_pi_cache = (struct, info)
        return info

    def _parent_in_small_ring(self, info, a, max_ring=8):
        """Is parent heavy atom `a` in a ring of at most `max_ring` atoms?"""
        if a in info["ring"]:
            return info["ring"][a]
        syms, adj = info["syms"], info["adj"]
        heavy = lambda k: [j for j in adj.get(k, ()) if syms[j] != "H"]
        found = False
        nbs = heavy(a)
        for x in range(len(nbs)):
            for y in range(x + 1, len(nbs)):
                seen, q = {a, nbs[x]}, deque([(nbs[x], 1)])
                while q and not found:
                    u, dist = q.popleft()
                    if u == nbs[y]:
                        found = True
                        break
                    if dist >= max_ring - 1:
                        continue
                    for v in heavy(u):
                        if v not in seen:
                            seen.add(v)
                            q.append((v, dist + 1))
                if found:
                    break
            if found:
                break
        info["ring"][a] = found
        return found

    @staticmethod
    def _parent_is_carbonyl_c(info, c):
        """Parent carbon bonded to a terminal O (no other partner, no H)."""
        syms, adj = info["syms"], info["adj"]
        return syms[c] == "C" and any(
            syms[o] == "O" and adj.get(o) == [c] for o in adj.get(c, ()))

    def _parent_n_pi_partner(self, info, n):
        """(partner, forced) of parent N `n`'s pi bond in the parent's best
        closed-shell structure (the formal-charge matching), or None when that structure
        cannot be read here (an atom with several valence states or none,
        no single pi partner). `forced`: forbidding that pi bond makes the
        best structure worse, so no equally good Kekule structure puts it
        elsewhere."""
        if n in info["pi"]:
            return info["pi"][n]
        syms, adj = info["syms"], info["adj"]
        if info["systems"] is None:
            states = {i: _fc_states(syms, adj, i) for i in adj if syms[i] != "H"}
            pi_atoms = {i for i, st in states.items()
                        if st is not None and any(m > 0 or on for m, _q, on in st)}
            hadj = {i: [j for j in adj[i] if j in pi_atoms] for i in pi_atoms}
            systems = _fc_components(hadj)
            info["systems"] = (states, {i: k for k, sysm in enumerate(systems) for i in sysm},
                               systems, {})
        states, sys_of, systems, solved = info["systems"]
        result = None
        k = sys_of.get(n)
        if k is not None and all(states.get(i) is not None and len(states[i]) == 1
                                 for i in systems[k]):
            system = systems[k]
            pick = {i: states[i][0] for i in system}

            def key(charge, pairs):
                bad = chg = 0
                for i, q in charge.items():
                    b, c = _fc_atom_flags(syms[i], q)
                    bad += b
                    chg += c
                return (bad, chg, abs(sum(charge.values())), -sum(pairs.values()))

            if k not in solved:
                charge, pairs = _fc_match(syms, system, adj, pick)
                solved[k] = (key(charge, pairs), pairs)
            key0, pairs = solved[k]
            partners = [j for j in adj[n] if syms[j] != "H" and pairs.get(frozenset((n, j)))]
            if len(partners) == 1:
                j = partners[0]
                charge1, pairs1 = _fc_match(syms, system, adj, pick, forbid={frozenset((n, j))})
                result = (j, key(charge1, pairs1) > key0)
        info["pi"][n] = result
        return result

    def _parent_cut_imine_n(self, idx, anchor, species, coords):
        """COF-only: (parent info, parent N, parent anchor, parent
        partners) when fragment atom `idx` is a cut imine-type N kept on
        `anchor` - in the parent an open-chain N with exactly two C partners,
        no H and no metal - else None."""
        if species[idx] != "N" or getattr(self, "_parent_struct", None) is None:
            return None
        pn = self._parent_index_for_position(coords[idx])
        px = self._parent_index_for_position(coords[anchor])
        if pn is None or px is None:
            return None
        info = self._parent_pi_graph()
        syms, adj = info["syms"], info["adj"]
        if syms[pn] != "N" or pn not in adj or pn in info["on_metal"]:
            return None
        nbs = adj[pn]
        # C-N-C only: a hydrazone/azine C=N-N has its own tautomers (the
        # parent matching can read it as azo; 635, 637 got worse).
        if len(nbs) != 2 or any(syms[j] != "C" for j in nbs) or px not in nbs:
            return None
        if self._parent_in_small_ring(info, pn):
            return None
        return info, pn, px, nbs

    def _fragment_formal_charge(self, species, coords):
        """(formal charge, implausible charges) of a COF fragment's non-metal
        molecules (the same estimator as for MOFs, COF bond rules, metals counted M(II)),
        or None when a molecule has no closed-shell reading here."""
        pos = np.asarray(coords, dtype=float)
        n = len(species)
        adj = {i: [] for i in range(n) if species[i] not in self.METALS}
        if n >= 2:
            D = np.linalg.norm(pos[:, None, :] - pos[None, :, :], axis=-1)
            for i, j in zip(*np.where(np.triu(D < 2.3, 1))):
                i, j = int(i), int(j)
                if i in adj and j in adj and self.is_valid_bond(species[i], species[j], float(D[i, j])):
                    adj[i].append(j)
                    adj[j].append(i)
        q = 2 * sum(1 for s in species if s in self.METALS)
        bad = 0
        for comp in _fc_components(adj):
            r = _fc_molecule(species, comp, adj)
            if r is None:
                return None
            q += r[0]
            bad += r[1]
        return q, bad

    def cof_formal_charge_of(self, species, coords):
        """Net closed-shell formal charge of a COF fragment, or None when it
        has no plausible closed-shell reading (the writer holds both)."""
        r = self._fragment_formal_charge(species, coords)
        if r is None or r[1]:
            return None
        return r[0]

    def cof_parent_formal_charge(self, struct):
        """Net formal charge of a COF parent cell as fragmented (discrete
        guests stripped, metals counted M(II)), or None when it cannot be
        judged (a molecule with no plausible closed-shell reading). Nonzero
        means an ionic framework deposited without its counter-ions (or with
        them stripped as guests), or H missing; recorded as parent_charge=
        on every frame."""
        try:
            s = self._strip_discrete_guests(struct)
        except Exception:
            s = struct
        syms = [site.species_string for site in s]
        adj = {i: set() for i, x in enumerate(syms) if x not in self.METALS}
        centers, points, _images, dists = s.get_neighbor_list(2.3)
        for i, j, d in zip(centers, points, dists):
            i, j = int(i), int(j)
            if i != j and i in adj and j in adj and self.is_valid_bond(syms[i], syms[j], float(d)):
                adj[i].add(j)
                adj[j].add(i)
        adj = {i: sorted(v) for i, v in adj.items()}
        q = 2 * sum(1 for x in syms if x in self.METALS)
        for comp in _fc_components(adj):
            r = _fc_molecule(syms, comp, adj)
            if r is None or r[1]:
                return None
            q += r[0]
        return q

    # A bare sp3 carbon: two single bonds (C-C >= 1.45, C-N >= 1.42,
    # C-O >= 1.38 A), 100-118 deg, no H and no third partner, between two
    # SATURATED atoms (C with four partners, N three, O two). No closed-shell
    # reading exists without its two H; CoRE-COF 141/142/144/145 draw every
    # CH2 of their bridges this way (C-C 1.53-1.54 A, 110-112 deg, partners
    # sp3 C). The saturated-partner and angle rules exclude distorted models
    # whose geometry only looks sp3: 160 (an alkyne C drawn with its triple
    # bond at 1.52 A) and 860 (an sp2 C drawn C=C at 1.51 A, 124 deg).
    _BARE_SP3_MIN = {"C": 1.45, "N": 1.42, "O": 1.38}
    _SATURATED_PARTNERS = {"C": 4, "N": 3, "O": 2}

    def _repair_bare_sp3_ch2(self, struct):
        """Add the two H of every bare sp3 CH2 of a COF parent.
        Returns (structure, number of CH2 completed); the input is returned
        unchanged when there is none. Parent atoms are never moved; a site
        whose H would come closer than 0.9 A to any atom is left as drawn.
        Excludes aromatic C (short bonds), alkyne C (linear), any C that has
        an H or a third partner, C bonded to a metal, C wider than 118 deg and
        C next to an unsaturated atom (sp2/sp partner: may itself be sp2/sp)."""
        syms = [site.species_string for site in struct]
        bl = self.cap_bond_length("C")
        new_h = []

        def partners(i):
            return [n for n in struct.get_neighbors(struct[i], 2.3)
                    if self.is_valid_bond(syms[i], n.species_string, float(n.nn_distance))]

        for a, sym in enumerate(syms):
            if sym != "C":
                continue
            nbs = partners(a)
            if len(nbs) != 2 or any(n.species_string not in self._BARE_SP3_MIN for n in nbs):
                continue
            if any(float(n.nn_distance) < self._BARE_SP3_MIN[n.species_string] for n in nbs):
                continue
            if any(len(partners(n.index)) != self._SATURATED_PARTNERS[n.species_string]
                   for n in nbs):
                continue
            pos = struct[a].coords
            u = [(n.coords - pos) / float(n.nn_distance) for n in nbs]
            ang = float(np.degrees(np.arccos(np.clip(np.dot(u[0], u[1]), -1.0, 1.0))))
            if not 100.0 <= ang <= 118.0:
                continue
            b = -(u[0] + u[1])
            b /= np.linalg.norm(b)
            nrm = np.cross(u[0], u[1])
            nrm /= np.linalg.norm(nrm)
            hs = [pos + bl * (0.577 * b + sgn * 0.816 * nrm) for sgn in (1, -1)]
            near = min(
                (float(np.linalg.norm(m.coords - h)) for h in hs
                 for m in struct.get_sites_in_sphere(h, 1.0) if m.index != a),
                default=np.inf)
            if near < 0.9:
                continue
            new_h.append(hs)
        if not new_h:
            return struct, 0
        out = struct.copy()
        for hs in new_h:
            for h in hs:
                out.append("H", h, coords_are_cartesian=True)
        return out, len(new_h)

    def cof_repair_parent(self, struct):
        """The bare-CH2 repair, kept only when it turns a parent with no
        closed-shell reading into a neutral one. Otherwise - the parent
        already had a reading, or still has none, or comes out charged - the
        parent is fragmented as drawn. Returns (structure, number of CH2)."""
        rep, n = self._repair_bare_sp3_ch2(struct)
        if not n:
            return struct, 0
        if self.cof_parent_formal_charge(struct) is not None:
            return struct, 0
        if self.cof_parent_formal_charge(rep) != 0:
            return struct, 0
        return rep, n

    def _balance_formal_charge(self, species, coords, capped_h_indices, label=""):
        """COF: when a finished fragment is not formally neutral, choose
        the H count of its cut imine-type N - =NH or -NH2, the two readings
        such an N has - so that it is.

        `_parent_cut_n_retained_order` reads each cut from the parent, and
        that is right wherever the parent's closed-shell structure is local.
        Where it is not, the fragment cannot follow it: parents drawn without
        an N-H at some imine sites (232, 778, 1018), whose only neutral reading
        is a framework-wide quinoid, and fragments whose correct =NH caps leave
        no closed-shell pairing (1171, 178, 1093). For those the fragment
        decides, one cut N at a time, taking the move that most lowers
        (implausible charges, |charge|); each N moves at most once, and the
        moves are kept only if the fragment ends neutral (all or nothing).

        Touches nothing else: only an N that the parent rule recognises as a
        cut imine-type N, only cap H (added, or one of its own caps removed),
        and only when the fragment is charged. Returns balanced=False always,
        so the COF dedupe and parity steps still run.
        """
        start = self._fragment_formal_charge(species, coords)
        if start is None or start == (0, 0):
            return species, coords, capped_h_indices, False
        start_species, start_coords = species, coords
        species = list(species)
        coords = [np.asarray(c, dtype=float) for c in coords]
        caps = list(capped_h_indices)

        def site(i):
            if species[i] != "N":
                return None
            heavy = [j for j in range(len(species)) if j != i and species[j] != "H"
                     and self.is_valid_bond("N", species[j], float(np.linalg.norm(coords[i] - coords[j])))]
            if len(heavy) != 1:
                return None
            hs = [j for j in range(len(species)) if species[j] == "H"
                  and self.is_valid_bond("N", "H", float(np.linalg.norm(coords[i] - coords[j])))]
            if len(hs) not in (1, 2) or not set(hs) <= set(caps):
                return None
            if self._parent_cut_imine_n(i, heavy[0], species, coords) is None:
                return None
            return heavy[0], hs

        sites = [i for i in range(len(species)) if site(i) is not None]
        key = lambda fc: (fc[1], abs(fc[0]))
        cur = start
        moved = set()
        while cur != (0, 0):
            best = None
            for i in sites:
                if i in moved:
                    continue
                c, hs = site(i)
                if len(hs) == 1:
                    uc = coords[c] - coords[i]
                    uh = coords[hs[0]] - coords[i]
                    d = -(uc / np.linalg.norm(uc) + uh / np.linalg.norm(uh))
                    if np.linalg.norm(d) < 1e-6:
                        continue
                    p = coords[i] + self.cap_bond_length("N") * d / np.linalg.norm(d)
                    trial = (species + ["H"], coords + [p])
                else:
                    gone = max(hs)
                    trial = ([s for k, s in enumerate(species) if k != gone],
                             [x for k, x in enumerate(coords) if k != gone])
                fc = self._fragment_formal_charge(*trial)
                if fc is not None and key(fc) < key(cur) and (best is None or key(fc) < key(best[0])):
                    best = (fc, i, hs)
            if best is None:
                break
            fc, i, hs = best
            moved.add(i)
            if len(hs) == 1:
                c, _ = site(i)
                uc = coords[c] - coords[i]
                uh = coords[hs[0]] - coords[i]
                d = -(uc / np.linalg.norm(uc) + uh / np.linalg.norm(uh))
                species.append("H")
                coords.append(coords[i] + self.cap_bond_length("N") * d / np.linalg.norm(d))
                caps.append(len(species) - 1)
            else:
                gone = max(hs)
                species = [s for k, s in enumerate(species) if k != gone]
                coords = [x for k, x in enumerate(coords) if k != gone]
                caps = [k - (k > gone) for k in caps if k != gone]
                sites = [k - (k > gone) for k in sites if k != gone]
                moved = {k - (k > gone) for k in moved}
            cur = fc
        if cur != (0, 0):
            # All or nothing: a part-way result (e.g. -2 -> -1) leaves an odd
            # electron count that the parity repair would then pay for with
            # an H somewhere unrelated. Keep the parent rule's caps instead.
            return start_species, start_coords, list(capped_h_indices), False
        if moved:
            print(f"  -> COF charge: re-read {len(moved)} cut imine N (=NH/-NH2) for "
                  f"'{label}': formal charge {start[0]} -> 0.")
        return species, coords, caps, False

    def _parent_cut_n_retained_order(self, idx, anchor, species, coords):
        """COF-only: order of the bond a cut N keeps to `anchor`, read
        from the parent's structure instead of the bond's length, or None
        (then the length decides, as before).

        Applies to an imine-type N: in the parent it has exactly two heavy
        partners, no H, no metal, and is not itself in a ring (a pyridinic
        ring N is never a cut site and has no unique Kekule bond). One of its
        two bonds carries the pi bond. The CoRE-COF models draw these lengths
        without regard to order - C=N at 1.38-1.51 A, aryl C-N at 1.33-1.36 A,
        in 1017/38 both bonds at 1.35 A - so the length rule capped an N left
        on its ring carbon with one H (Ar-NH-, 147 atoms, 31 structures) and an
        N left on its aldimine CH with two (CH=NH2+, 76 atoms, 13 structures).

        The fragment stays closed-shell and neutral when every cut follows the
        parent's own closed-shell structure, so:
          * The parent's closed-shell matching, when N's pi partner is forced (no equally
            good Kekule structure moves it): order 2 to that partner, 1 to the
            other. This includes parents drawn without an amide/enamine N-H
            (1017, 232, 1018), whose only closed-shell reading puts N=C on the
            ring; following it keeps their fragments neutral, as before.
          * Otherwise (the matching ties, e.g. through an alternating cycle of
            a conjugated framework): a kept carbonyl carbon (amide) is order
            1, its pi bond being the C=O; with exactly one partner in a ring,
            the ring (aryl) C-N is single and the open-chain C=N double.
          * Otherwise None.

        Not covered (None, length decides): an N in a ring, on a metal, with
        a parent H or three heavy partners (sigma-complete: handled by
        _parent_unfilled_sigma_sites), an N with a non-carbon partner
        (hydrazone, azine, N-N), a parent with several valence states in the
        N's pi system (S, P, halogen oxo), and C cut sites.
        """
        site = self._parent_cut_imine_n(idx, anchor, species, coords)
        if site is None:
            return None
        info, pn, px, nbs = site
        pi = self._parent_n_pi_partner(info, pn)
        if pi is not None and pi[1]:
            return 2 if pi[0] == px else 1
        if self._parent_is_carbonyl_c(info, px):
            # Amide N-C(=O): the carbon's pi bond is its C=O (where the
            # matching cannot decide: an amide drawn without its N-H scores
            # N- and O- alike).
            return 1
        py = nbs[0] if nbs[1] == px else nbs[1]
        rx, ry = self._parent_in_small_ring(info, px), self._parent_in_small_ring(info, py)
        if rx and not ry:
            return 1
        if ry and not rx:
            return 2
        return None

    def _heteroatom_parity_repair(self, species, coords, capped_h_indices, label):
        """COF-only: pair the odd electron on a functional-group N/O.

        The generic repair could only reach carbon on conjugated patches: the
        bond-order gate reads delocalised bonds by length, so a phthalocyanine
        meso aza-N (two 1.33 A C-N) scores valence 4 and a C=O scores 2, and
        both were refused. The H then went onto a ring carbon, making an sp3
        CH2 whose added H is necessarily out of the ring plane (823, 824).
        On a conjugated patch an H atom added to - or removed from - any
        conjugated site pairs the electron, so the functional groups are
        tried first because their result stays planar:
          A. add H, in plane, to a pyridinic ring N (two C neighbours, no H,
             not on a metal; rings up to 16 atoms) -> pyrrole-type N-H; to a
             terminal =N-H cap on an sp2 carbon (a cut imine end) -> -NH2; or
             to a carbonyl O on an sp2 carbon -> enol/phenol O-H;
          B. remove a cap H this model placed on a conjugated N (two heavy
             neighbours, that one H) or on an O of an sp2 C or N (a capped
             nitro O-H goes back to -NO2).
        Excluded, left to the generic path: acyclic imine/azine N with no H
        (the linkage nitrogen), metal-bound N, removing H from -NH2 or =N-H
        caps (leaves a nitrene-like end), parent hydrogens, and anything not
        attached to an sp2 atom. Assumes the
        unpaired electron lives in the one conjugated system - true for the
        fused/aromatic patches measured, not verified per fragment.
        """
        n = len(species)
        pos = [np.asarray(c, dtype=float) for c in coords]
        metals = self.METALS
        adj = [[j for j in range(n) if j != i and self.is_valid_bond(
                    species[i], species[j], float(np.linalg.norm(pos[i] - pos[j])))]
               for i in range(n)]

        def heavy(i):
            return [j for j in adj[i] if species[j] != "H" and species[j] not in metals]

        def hyd(i):
            return [j for j in adj[i] if species[j] == "H"]

        def on_metal(i):
            return any(species[j] in metals for j in adj[i])

        def sp2_carbon(j):
            return species[j] == "C" and len([k for k in adj[j] if species[k] not in metals]) == 3

        def sp2_nitrogen(j):
            return species[j] == "N" and not hyd(j) and len(heavy(j)) == 3

        # Up to 16-membered: a phthalocyanine meso aza-N sits only in the
        # 16-atom inner macrocycle. Larger pore-sized cycles are not rings here.
        def in_ring(i, a, b, max_bonds=15):
            seen, q = {i, a}, deque([(a, 0)])
            while q:
                u, d = q.popleft()
                if u == b:
                    return True
                if d >= max_bonds:
                    continue
                for v in heavy(u):
                    if v not in seen:
                        seen.add(v)
                        q.append((v, d + 1))
            return False

        def clearance(p_new, parent):
            return min((float(np.linalg.norm(p_new - pos[j]))
                        for j in range(n) if j != parent), default=float("inf"))

        def only_parent_bonded(p_new, parent):
            return all(j == parent or not self.is_valid_bond(
                species[j], "H", float(np.linalg.norm(p_new - pos[j]))) for j in range(n))

        # Tier A: candidate positions, all in the plane of the parent's sp2 frame.
        add_sites = []
        for i, sp in enumerate(species):
            if sp not in ("N", "O") or on_metal(i):
                continue
            hv = heavy(i)
            if sp == "N" and len(hv) == 1 and len(hyd(i)) == 1 and sp2_carbon(hv[0]):
                # Terminal =N-H cap (a cut imine end) -> -NH2, second H in the
                # plane the C-N-H already defines.
                h0 = hyd(i)[0]
                uc = pos[hv[0]] - pos[i]
                uh = pos[h0] - pos[i]
                uc, uh = uc / np.linalg.norm(uc), uh / np.linalg.norm(uh)
                d = -(uc + uh)
                if np.linalg.norm(d) < 1e-6:
                    continue
                d = d / np.linalg.norm(d)
                add_sites.append(("imine-NH", i, [pos[i] + self.cap_bond_length("N") * d]))
                continue
            if hyd(i):
                continue
            if sp == "N" and len(hv) == 2 and all(species[j] == "C" for j in hv) \
                    and any(sp2_carbon(j) for j in hv) and in_ring(i, hv[0], hv[1]):
                u0 = pos[hv[0]] - pos[i]
                u1 = pos[hv[1]] - pos[i]
                u0, u1 = u0 / np.linalg.norm(u0), u1 / np.linalg.norm(u1)
                bis, nrm = -(u0 + u1), np.cross(u0, u1)
                if np.linalg.norm(bis) < 1e-6 or np.linalg.norm(nrm) < 1e-6:
                    continue
                bis, nrm = bis / np.linalg.norm(bis), nrm / np.linalg.norm(nrm)
                side = np.cross(nrm, bis)
                bl = self.cap_bond_length("N")
                cands = [pos[i] + bl * (np.cos(np.deg2rad(t)) * bis + np.sin(np.deg2rad(t)) * side)
                         for t in range(-20, 21, 5)]
                add_sites.append(("ring-N", i, cands))
            elif sp == "O" and len(hv) == 1 and sp2_carbon(hv[0]):
                c = hv[0]
                others = [k for k in adj[c] if k != i and species[k] not in metals]
                if len(others) != 2:
                    continue
                ax = pos[i] - pos[c]
                ax = ax / np.linalg.norm(ax)
                nrm = np.cross(pos[others[0]] - pos[c], pos[others[1]] - pos[c])
                if np.linalg.norm(nrm) < 1e-6:
                    continue
                w = np.cross(nrm / np.linalg.norm(nrm), ax)
                w = w / np.linalg.norm(w)
                bl = self.cap_bond_length("O")
                t = np.deg2rad(180.0 - 109.5)
                cands = [pos[i] + bl * (np.cos(t) * ax + sgn * np.sin(t) * w) for sgn in (1.0, -1.0)]
                add_sites.append(("carbonyl-O", i, cands))

        for floor in (1.8, 1.5):
            best = None
            for kind, i, cands in add_sites:
                for p_new in cands:
                    if not only_parent_bonded(p_new, i):
                        continue
                    g = clearance(p_new, i)
                    # Compared at 0.001 A: symmetry-equivalent sites (1105's
                    # N[29] and N[53]) have equal clearance up to rounding
                    # noise, and the raw comparison picked between them by
                    # CPU. A tie keeps the first site in atom order.
                    gr = round(g, 3)
                    if gr >= floor and (best is None or gr > round(best[0], 3)):
                        best = (g, kind, i, p_new)
            if best is not None:
                g, kind, i, p_new = best
                species = list(species) + ["H"]
                coords = list(coords) + [np.array(p_new, dtype=float)]
                capped_h_indices = list(capped_h_indices) + [len(species) - 1]
                print(f"QM-Fix [{kind}]: Added H to {species[i]}[{i}] in its ring plane "
                      f"to achieve even electron count for '{label}' (clearance {g:.2f} A).")
                return species, coords, capped_h_indices

        # Tier B: take back one of this model's own caps on a conjugated N/O.
        caps = set(capped_h_indices)
        for want in ("N", "O"):
            for h in sorted(caps):
                if not (0 <= h < n) or species[h] != "H":
                    continue
                par = [j for j in adj[h] if species[j] != "H"]
                if len(par) != 1 or species[par[0]] != want or on_metal(par[0]):
                    continue
                p = par[0]
                # A cap standing in for a sigma bond the parent really has is
                # not this model's to take back: removing it leaves the radical
                # the cap was placed to avoid.
                if self._is_parent_cut_sigma_site(p, species, coords):
                    continue
                hv = heavy(p)
                # O may hang off an sp2 N too: a capped nitro O (N-O-H) goes
                # back to a proper -NO2.
                if len(hyd(p)) != 1 or not any(
                        sp2_carbon(j) or (want == "O" and sp2_nitrogen(j)) for j in hv):
                    continue
                if (want == "N" and len(hv) != 2) or (want == "O" and len(hv) != 1):
                    continue
                keep = [k for k in range(n) if k != h]
                species = [species[k] for k in keep]
                coords = [coords[k] for k in keep]
                capped_h_indices = [k - 1 if k > h else k for k in capped_h_indices if k != h]
                print(f"QM-Fix [cap-{want}H]: Removed capping H from {want}[{p}] "
                      f"to achieve even electron count for '{label}'.")
                return species, coords, capped_h_indices
        return None

    def _skip_saturated_h_cap(self, idx, species, coords):
        """COF-only: never cap an atom whose valence is already satisfied.

        `_cap_open_oxygens` decides purely from connectivity, which mistakes
        triple-bonded atoms for under-coordinated ones:
          * a nitrile nitrogen (Ar-C#N) has one heavy neighbour and no H, the
            same signature as a severed amine, but C#N already uses all three
            of its valences - protonating it gives a spurious N-H on the
            nitrile;
          * an alkyne carbon (Ar-C#C-Ar) has two heavy neighbours and no H,
            the same signature as an aromatic edge carbon that lost its H,
            but 3 + 1 already completes it.
        Counting bond order separates these from the genuine cases: a real
        aromatic edge carbon's two ~1.39 A bonds score only 2, and a severed
        amine nitrogen's single ~1.40 A bond scores 1.
        """
        target = {"C": 4, "N": 3, "O": 2}.get(species[idx])
        if target is None:
            return False
        if species[idx] == "C":
            # A linear, H-free carbon with two heavy neighbours is sp (C#C or
            # C=C=C) and complete, however the model draws its lengths: 610's
            # Ar-C#C-Ar has a 1.26 A triple, read as double, and every alkyne
            # carbon was given an extra H.
            pos = np.array(coords[idx], dtype=float)
            nb = [j for j, spj in enumerate(species) if j != idx and self.is_valid_bond(
                "C", spj, float(np.linalg.norm(pos - np.array(coords[j], dtype=float))))]
            if len(nb) == 2 and all(species[j] != "H" for j in nb):
                u = np.array(coords[nb[0]], dtype=float) - pos
                v = np.array(coords[nb[1]], dtype=float) - pos
                cosang = float(np.dot(u, v)) / (np.linalg.norm(u) * np.linalg.norm(v))
                if cosang <= np.cos(np.deg2rad(165.0)):
                    return True
        return self._local_valence_used(idx, species, coords) >= target

    def _heavy_neighbours(self, idx, species, coords):
        """Indices of the non-hydrogen atoms bonded to `idx`."""
        sp = species[idx]
        pos = np.array(coords[idx], dtype=float)
        out = []
        for j, spj in enumerate(species):
            if j == idx or spj == "H":
                continue
            d = float(np.linalg.norm(pos - np.array(coords[j], dtype=float)))
            if self.is_valid_bond(sp, spj, d):
                out.append(j)
        return out

    def _drawn_nitrile_partner(self, idx, species, coords):
        """COF-only: the other end of a nitrile, however long the CIF drew it.

        Bond order is read from length everywhere else here, which is right
        for a crystal but wrong for the idealised models in this collection:
        903 draws its six nitriles with a 1.38 A C-N distance instead of
        1.15 A, so the group was perceived as a single bond, the carbon looked
        one valence short and the nitrogen two, and every C#N came back as
        CH-NH2 - three spurious hydrogens apiece, one of them landing 1.21 A
        from a ring hydrogen.

        Geometry settles it without the length. A nitrile carbon has exactly
        two heavy neighbours, one of them a nitrogen with no other heavy
        neighbour, and the three atoms are collinear; nothing else in these
        frameworks puts a terminal nitrogen at the end of a straight line. The
        angle is the whole test, so a nitrile drawn at its true length matches
        too and scores the same as before.

        Returns the partner index, or None.
        """
        sp = species[idx]
        if sp not in ("C", "N"):
            return None
        heavy = self._heavy_neighbours(idx, species, coords)
        if sp == "N":
            if len(heavy) != 1 or species[heavy[0]] != "C":
                return None
            c_idx, n_idx = heavy[0], idx
        else:
            c_idx = idx
            ns = [j for j in heavy if species[j] == "N"
                  and len(self._heavy_neighbours(j, species, coords)) == 1]
            if len(heavy) != 2 or len(ns) != 1:
                return None
            n_idx = ns[0]
        c_heavy = self._heavy_neighbours(c_idx, species, coords)
        if len(c_heavy) != 2 or n_idx not in c_heavy:
            return None
        other = c_heavy[0] if c_heavy[1] == n_idx else c_heavy[1]
        c = np.array(coords[c_idx], dtype=float)
        va = np.array(coords[n_idx], dtype=float) - c
        vb = np.array(coords[other], dtype=float) - c
        na, nb = np.linalg.norm(va), np.linalg.norm(vb)
        if na < 1e-9 or nb < 1e-9:
            return None
        ang = np.degrees(np.arccos(np.clip(float(np.dot(va, vb)) / (na * nb), -1.0, 1.0)))
        if ang < 165.0:
            return None
        return n_idx if idx == c_idx else c_idx

    def _severed_alkyne_terminus(self, t_idx, anchor_idx, species, coords):
        """COF-only: is this bare carbon the end of a cut C#C?

        True when its one heavy neighbour is a carbon with exactly two heavy
        neighbours, no H, a linear (>= 165 deg) frame, and a bond <= 1.30 A.
        Judged from geometry because idealised entries draw C#C anywhere up to
        1.26 A; 1.30 A keeps a cumulene C=C=C (~1.31) out.
        """
        if species[t_idx] != "C" or species[anchor_idx] != "C":
            return False
        pos = lambda k: np.array(coords[k], dtype=float)
        if float(np.linalg.norm(pos(t_idx) - pos(anchor_idx))) > 1.30:
            return False
        a_nb = [j for j, spj in enumerate(species) if j != anchor_idx
                and self.is_valid_bond("C", spj, float(np.linalg.norm(pos(anchor_idx) - pos(j))))]
        a_heavy = [j for j in a_nb if species[j] != "H"]
        if len(a_heavy) != 2 or len(a_nb) != 2 or t_idx not in a_heavy:
            return False
        other = a_heavy[0] if a_heavy[1] == t_idx else a_heavy[1]
        u = pos(t_idx) - pos(anchor_idx)
        v = pos(other) - pos(anchor_idx)
        ang = np.degrees(np.arccos(np.clip(float(np.dot(u, v)) / (np.linalg.norm(u) * np.linalg.norm(v)), -1.0, 1.0)))
        return ang >= 165.0

    def _severed_alkene_terminus(self, t_idx, anchor_idx, species, coords):
        """COF-only: is this bare carbon the far half of a severed C=C?

        The vinylene carry-over exists so a block keeps an intact sp2 vinyl
        terminus, Ar-CH=CH2, instead of collapsing to a tetrahedral Ar-CH3 -
        but the capper sizes the terminus from the bond LENGTH, and several
        entries here draw the whole framework at one distance. 187 draws every
        C-C at 1.40 A, so its three vinylene termini were read as single bonds
        and came back as methyls.

        Valence decides it where length cannot. The anchor is a carbon with
        exactly two heavy neighbours and exactly one hydrogen: three
        substituents in all, so in a neutral closed-shell molecule it must
        double-bond one of them. The other heavy neighbour is a ring or branch
        carbon with its own full complement, so the only partner left is this
        bare, hydrogen-free carbon hanging off the cut. A severed aryl bond
        does not match - there the anchor sits in a ring and carries three
        heavy neighbours - and neither does an sp3 chain, whose anchor carries
        two hydrogens.
        """
        if species[t_idx] != "C" or species[anchor_idx] != "C":
            return False
        pos = lambda k: np.array(coords[k], dtype=float)

        def nbrs(k):
            out = []
            for j, spj in enumerate(species):
                if j == k:
                    continue
                if self.is_valid_bond(species[k], spj,
                                      float(np.linalg.norm(pos(k) - pos(j)))):
                    out.append(j)
            return out

        # Deliberately NOT a condition on this carbon's own hydrogens. The
        # capper asks before placing any, the QA report asks afterwards, and
        # both must get the same answer or the report contradicts the code that
        # wrote the file. The anchor carries the whole discriminator anyway.
        if [j for j in nbrs(t_idx) if species[j] != "H"] != [anchor_idx]:
            return False
        # This rule exists for entries that draw a C=C at aromatic length, not
        # to overrule a length that is unambiguous. 1.47 A and beyond is a
        # plain single bond whatever the environment looks like: 402 has a
        # saturated carbon at 1.53 A whose parent is simply missing a hydrogen,
        # and without this guard it was read as an alkene.
        if float(np.linalg.norm(pos(t_idx) - pos(anchor_idx))) > 1.46:
            return False
        a_nb = nbrs(anchor_idx)
        a_heavy = [j for j in a_nb if species[j] != "H"]
        a_h = [j for j in a_nb if species[j] == "H"]
        if len(a_heavy) != 2 or len(a_h) != 1 or t_idx not in a_heavy:
            return False
        other = a_heavy[0] if a_heavy[1] == t_idx else a_heavy[1]
        if len(nbrs(other)) < 3:
            return False
        # Sanity check the anchor really is planar; a distorted or broken site
        # is left to the length-based path rather than forced into a double bond.
        n = np.cross(pos(t_idx) - pos(anchor_idx), pos(other) - pos(anchor_idx))
        nn = np.linalg.norm(n)
        if nn < 1e-8:
            return False
        v = pos(a_h[0]) - pos(anchor_idx)
        nv = np.linalg.norm(v)
        if nv < 1e-8:
            return False
        out_of_plane = abs(90.0 - np.degrees(np.arccos(
            np.clip(abs(float(np.dot(v / nv, n / nn))), -1.0, 1.0))))
        return out_of_plane <= 20.0

    def _local_valence_used(self, idx, species, coords):
        """Valence already consumed at `idx`, counting bond ORDER not just
        neighbour count. An aromatic bond (C-C 1.39, C-N 1.38) scores 1, so
        ordinary aromatic sites behave exactly as before; only genuinely short
        double/triple bonds (imine C=N, carbonyl C=O, nitrile C#N) score more
        and correctly reduce the number of capping hydrogens.

        A nitrile is scored from its geometry rather than its length, because
        some entries here draw it far too long; see _drawn_nitrile_partner.
        """
        used = 0
        sp = species[idx]
        pos = np.array(coords[idx], dtype=float)
        nitrile = self._drawn_nitrile_partner(idx, species, coords)
        for j, spj in enumerate(species):
            if j == idx:
                continue
            d = float(np.linalg.norm(pos - np.array(coords[j], dtype=float)))
            if not self.is_valid_bond(sp, spj, d):
                continue
            if j == nitrile:
                used += 3
                continue
            used += (1 if spj == "H"
                     else self._terminal_bond_order(sp, spj, d, self._length_scale()))
        return used

    def _cap_severed_double_bond_sites(self, species, coords, capped_h_flags):
        """COF-only: cap C/N atoms left with only ONE bonded HEAVY neighbor
        after a double bond was cleaved during node/linker partitioning (e.g.
        an imine C=N cut). The atom may already carry its own native H (e.g.
        an aldimine ArCH=N- carbon keeps its native H after the =N side is
        cut) or none at all (e.g. a bare imine nitrogen ArN=CH-), so the
        number of hydrogens needed is a true valence deficit
        (target_valence - heavy_neighbors - existing_H), not a fixed count.
        A genuine aromatic/carbonyl carbon or nitrogen always keeps >=2 heavy
        neighbors, so "exactly 1 heavy neighbor" is a safe, narrow marker for
        this specific cut-site case and never fires on already-complete
        atoms.
        """
        target_valence = {"C": 4, "N": 3}
        heavy_idx = [i for i, sp in enumerate(species) if sp in target_valence]
        planarize_targets = []
        alkyne_extra_h = []
        for i in heavy_idx:
            if i >= len(species):
                continue
            sp = species[i]
            pos = np.array(coords[i], dtype=float)
            heavy_nbrs = []
            h_count = 0
            for j, spj in enumerate(species):
                if j == i:
                    continue
                d = np.linalg.norm(pos - np.array(coords[j], dtype=float))
                if self.is_valid_bond(sp, spj, d):
                    if spj == "H":
                        h_count += 1
                    else:
                        heavy_nbrs.append(j)
            if len(heavy_nbrs) != 1:
                continue
            anchor = heavy_nbrs[0]
            # The remaining heavy bond may well be a DOUBLE bond: an imine that
            # was cut on the far side of its nitrogen leaves Ar-CH=N with the
            # C=N intact. Counting it as one bond over-hydrogenates the atom -
            # an imine nitrogen would pick up two H and become an iminium
            # cation (four bonds on N) instead of the neutral aldimine
            # Ar-CH=NH. Bond length separates the cases cleanly here (C=N
            # ~1.28 A vs aromatic C-N ~1.38 A and amine C-N ~1.47 A), so use it
            # to charge the anchor its true bond order.
            anchor_d = float(np.linalg.norm(pos - np.array(coords[anchor], dtype=float)))
            if sp == "C" and self._severed_alkyne_terminus(i, anchor, species, coords):
                # Cut alkyne end: exactly one H, on the C#C axis. The bond is
                # read from geometry, not length - 610 draws its C#C at 1.26 A,
                # past the triple cutoff, and got =CH2 - and the sp2 cleanup
                # below would bend the H to 120 degrees (271, 272, 259).
                axis = pos - np.array(coords[anchor], dtype=float)
                axis = axis / np.linalg.norm(axis)
                on_axis = pos + self.cap_bond_length("C") * axis
                my_h = [j for j, spj in enumerate(species) if spj == "H" and j != i
                        and self.is_valid_bond("C", "H", float(np.linalg.norm(pos - np.array(coords[j], dtype=float))))]
                if not my_h:
                    species.append("H")
                    coords.append(on_axis)
                    if capped_h_flags is not None:
                        capped_h_flags.append(True)
                else:
                    keep_h = next((j for j in my_h if not (capped_h_flags and capped_h_flags[j])), my_h[0])
                    if capped_h_flags and capped_h_flags[keep_h]:
                        coords[keep_h] = on_axis
                    alkyne_extra_h.extend(j for j in my_h if j != keep_h
                                          and capped_h_flags and capped_h_flags[j])
                continue
            if self._severed_alkene_terminus(i, anchor, species, coords):
                # The far half of a cut vinylene bridge: two hydrogens, giving
                # the planar =CH2 the carry-over exists to preserve.
                anchor_order = 2
            elif self._drawn_nitrile_partner(i, species, coords) == anchor:
                # A nitrile nitrogen has exactly one heavy neighbour and no
                # hydrogen, which is also what a severed amine looks like, and
                # entries that draw the C#N at 1.38 A instead of 1.15 A defeat
                # the length test below. Its geometry does not: see
                # _drawn_nitrile_partner. 903's six nitriles were each given
                # two hydrogens here and came back as anilines.
                anchor_order = 3
            else:
                # An imine-type N reads its kept bond's order from the parent's
                # structure, not its drawn length; see
                # _parent_cut_n_retained_order. None: the length decides.
                anchor_order = (self._parent_cut_n_retained_order(i, anchor, species, coords)
                                if sp == "N" else None)
                if anchor_order is None:
                    anchor_order = self._terminal_bond_order(
                        sp, species[anchor], anchor_d, self._length_scale()
                    )
            deficit = target_valence[sp] - (anchor_order + h_count)
            # NOTE: `anchor_order` is read from the retained bond's own length,
            # which for a heavy atom is the parent's length - the coordinates
            # are never moved after the unwrap. An earlier version replaced
            # this with the SEVERED bond's order plus a clamp of
            # `target_valence[sp] - 1`, on the theory that the retained bond
            # never needs classifying. It does: the clamp charges the retained
            # bond a single unit of valence, so a site retaining a double bond
            # was capped one hydrogen too many - 1050's ring nitrogens came
            # back as N(=C)(H)(H), four bonds on nitrogen.
            if deficit <= 0:
                continue
            base = pos - np.array(coords[anchor], dtype=float)
            if np.linalg.norm(base) < 1e-8:
                continue
            new_h_indices = []
            for _ in range(deficit):
                before = len(species)
                self._place_capping_h_relaxing(i, base, self.cap_bond_length(sp), species, coords, capped_h_flags=capped_h_flags)
                if len(species) == before:
                    break
                new_h_indices.append(before)
            if new_h_indices:
                # The cone search only avoids steric clashes; it does not
                # target a specific bond angle. Placing >=2 new H on the same
                # atom this way can leave the first H nearly collinear with
                # the anchor bond (~180 degrees) instead of a proper
                # tetrahedral/trigonal angle. Locally relax just these new H
                # (everything else fixed) with UFF via RDKit to get correct
                # -NH2/-CH3-like angles. Only COF fragments reach this method
                # (all-organic elements), so UFF parameter coverage is safe.
                self.refine_h_geometry_with_rdkit(species, coords, capped_h_indices=new_h_indices)
                # Planarize a cap only where the parent really is sp2. For
                # nitrogen that is always the case here (a conjugated aryl
                # amine or an aldimine). For carbon it depends on bond order:
                # a double bond means a vinylidene =CH2 terminus, which is
                # planar, whereas a single bond means a genuine tetrahedral
                # -CH3 that must be left alone.
                if sp == "N" or anchor_order >= 2:
                    planarize_targets.append((i, list(new_h_indices)))

        if planarize_targets:
            self._planarize_conjugated_caps(species, coords, planarize_targets)

        if alkyne_extra_h:
            gone = set(alkyne_extra_h)
            keep = [k for k in range(len(species)) if k not in gone]
            species[:] = [species[k] for k in keep]
            coords[:] = [coords[k] for k in keep]
            if capped_h_flags is not None:
                capped_h_flags[:] = [capped_h_flags[k] for k in keep]

    def _planarize_conjugated_caps(self, species, coords, targets):
        """COF-only: force capping H on a terminal sp2 atom back into the plane
        of the conjugated system it hangs off.

        Such a nitrogen comes from a cleaved imine (Ar-N=CH-), so in the parent
        COF it is sp2 and rigorously coplanar with the ring, its lone pair
        conjugated into the sheet. Capping it as Ar-NH2 and relaxing with UFF
        instead reproduces an *isolated* aniline, which is pyramidal, and
        pushes the new H ~0.8 A out of the layer plane. In a stacked 2D dimer
        (layer spacing ~3.4 A) two such caps face each other and collapse to
        ~1.7 A H...H - a purely artificial clash sitting in exactly the
        interlayer region the dimer is built to represent. Restoring the sp2
        geometry is both the fix and the chemically faithful choice.

        The same holds for a vinylidene terminus (=CH2) left by a severed
        vinylene linkage, which is likewise sp2 and coplanar with its aryl ring.
        Callers must pass only genuinely sp2 parents: a terminal carbon holding
        a SINGLE bond to its neighbour is a real tetrahedral methyl, and
        flattening that would be chemically wrong.
        """
        from collections import deque

        def heavy_neighbors(idx):
            out = []
            ci = np.array(coords[idx], dtype=float)
            for j, spj in enumerate(species):
                if j == idx or spj == "H":
                    continue
                d = np.linalg.norm(ci - np.array(coords[j], dtype=float))
                if self.is_valid_bond(species[idx], spj, d):
                    out.append(j)
            return out

        for n_idx, h_indices in targets:
            h_indices = [h for h in h_indices if 0 <= h < len(species) and species[h] == "H"]
            if len(h_indices) not in (1, 2):
                continue
            nbrs = heavy_neighbors(n_idx)
            if len(nbrs) != 1:
                continue
            anchor = nbrs[0]

            # Conjugated system reached through the anchor; the N itself is part
            # of it, so seed the plane fit with both.
            seen = {n_idx, anchor}
            ring_atoms = [n_idx, anchor]
            q = deque([(anchor, 0)])
            while q:
                curr, depth = q.popleft()
                if depth >= 3:
                    continue
                for nb in heavy_neighbors(curr):
                    if nb in seen:
                        continue
                    seen.add(nb)
                    ring_atoms.append(nb)
                    q.append((nb, depth + 1))
            if len(ring_atoms) < 5:
                continue

            pts = np.array([coords[k] for k in ring_atoms], dtype=float)
            centroid = pts.mean(axis=0)
            _, _, vh = np.linalg.svd(pts - centroid, full_matrices=False)
            normal = vh[-1, :]
            # Only trust a genuinely flat conjugated system; a puckered or
            # sp3-rich neighbourhood keeps the UFF geometry.
            if float(np.abs((pts - centroid) @ normal).max()) > 0.35:
                continue

            npos = np.array(coords[n_idx], dtype=float)
            u = np.array(coords[anchor], dtype=float) - npos
            u = u - np.dot(u, normal) * normal
            nu = np.linalg.norm(u)
            if nu < 1e-8:
                continue
            u = u / nu
            perp = np.cross(normal, u)

            # sp2 nitrogen: the free slots sit at +/-120 deg from the N-anchor
            # bond, in the ring plane.
            slots = [
                np.cos(np.deg2rad(a)) * u + np.sin(np.deg2rad(a)) * perp
                for a in (120.0, -120.0)
            ]
            if len(h_indices) == 1:
                # Single H (e.g. after odd-electron correction): keep it in
                # whichever sp2 slot it already points closest to.
                hv = np.array(coords[h_indices[0]], dtype=float) - npos
                slots = [max(slots, key=lambda sl: float(np.dot(hv, sl)))]

            for h, direction in zip(h_indices, slots):
                bl = float(np.linalg.norm(np.array(coords[h], dtype=float) - npos))
                if not (0.7 < bl < 1.3):
                    bl = self.cap_bond_length(species[n_idx])
                coords[h] = npos + bl * direction

    def _relieve_cap_clashes(self, species, coords, capped_h_indices,
                             min_gap=1.8, capped_h_flags=None):
        """COF-only: swing a capping hydrogen away from whatever it is jammed
        against, keeping its bond length and its angle to the anchor.

        Two caps placed on neighbouring cut sites never see each other, so they
        can be aimed into the same pocket: 663's node is a benzene ring whose
        six amine caps sit on ortho carbons, and two of their hydrogens ended up
        1.45 A apart. Stacking two layers does the same across the gap, which is
        what this was first written for - 1234's bilayer had caps meeting at
        1.35 A while the material's own closest contact is 2.74 A.

        Caps are this model's own atoms, so unlike the framework they may be
        moved; nothing else is touched. Only hydrogens that are genuinely too
        close are considered, and only when a better direction exists.
        """
        if not capped_h_indices:
            return
        pos = [np.asarray(c, dtype=float) for c in coords]

        def bonded_to(idx):
            out = set()
            for j, spj in enumerate(species):
                if j == idx:
                    continue
                if self.is_valid_bond(species[idx], spj,
                                      float(np.linalg.norm(pos[idx] - pos[j]))):
                    out.add(j)
            return out

        def gap(idx, parent, probe=None, ignore=()):
            """Closest approach, skipping the atoms bonded to the same parent.

            A cap's geminal partners are placed by the bond angles, not by
            packing - a methyl's own hydrogens sit 1.78 A apart - so counting
            them would report every methyl cap as clashing and invite this pass
            to distort it while chasing a contact that is correct.
            """
            p = probe if probe is not None else pos[idx]
            best = float("inf")
            for j in range(len(species)):
                if j == idx or j == parent or j in ignore:
                    continue
                best = min(best, float(np.linalg.norm(p - pos[j])))
            return best

        # Several passes, worst contact first. One cap's move can open the way
        # for another that had nowhere to go, and a single ordered sweep leaves
        # exactly the mutually-blocking pairs that used to be resolved by
        # deleting one of them.
        moved = 0
        for _pass in range(4):
            moved_this_pass = 0
            order = sorted(
                (h for h in capped_h_indices
                 if 0 <= h < len(species) and species[h] == "H"),
                key=lambda h: (round(min((float(np.linalg.norm(pos[h] - pos[j]))
                                         for j in range(len(species)) if j != h),
                                        default=float("inf")), 3), h),
            )
            for h in order:
                parent, best_d = None, float("inf")
                for j, spj in enumerate(species):
                    if spj == "H" or j == h:
                        continue
                    d = float(np.linalg.norm(pos[h] - pos[j]))
                    if self.is_valid_bond(spj, "H", d) and d < best_d:
                        parent, best_d = j, d
                if parent is None:
                    continue
                geminal = bonded_to(parent) - {h}
                here = gap(h, parent, ignore=geminal)
                if here >= min_gap:
                    continue
                anchors = [
                    j for j, spj in enumerate(species)
                    if spj != "H" and j != parent
                    and self.is_valid_bond(species[parent], spj,
                                           float(np.linalg.norm(pos[parent] - pos[j])))
                ]
                if not anchors:
                    continue
                w = pos[parent] - pos[anchors[0]]
                nw = np.linalg.norm(w)
                if nw < 1e-9:
                    continue
                w = w / nw
                v = pos[h] - pos[parent]
                bl = float(np.linalg.norm(v))
                if bl < 1e-9:
                    continue
                # The group's own hydrogens are set by its bond angles, so a
                # rotation must not crowd them: turning one H of an -NH2 on its
                # own used to put it on top of its partner, and the pair was
                # then deleted as a duplicate. 663's node lost two hydrogens
                # that way.
                gem_h = [j for j in geminal if species[j] == "H"]
                gem_now = min((float(np.linalg.norm(pos[h] - pos[j]))
                               for j in gem_h), default=float("inf"))
                # An sp2 C-H / N-H cap belongs in its ring plane.
                # Swinging it round the cone below tips it out of
                # plane: 823's bay-region caps went 54 degrees out and 1.6 A
                # from their own ring neighbour to clear a 1.74 A H...H contact
                # that a small in-plane splay resolves. So splay in plane
                # first, and fall back to the cone only when that still leaves
                # a genuine collision (< 1.2 A).
                if (species[parent] in ("C", "N") and len(anchors) == 2
                        and not gem_h):
                    u0 = pos[anchors[0]] - pos[parent]
                    u1 = pos[anchors[1]] - pos[parent]
                    u0, u1 = u0 / np.linalg.norm(u0), u1 / np.linalg.norm(u1)
                    nrm = np.cross(u0, u1)
                    bis = -(u0 + u1)
                    if np.linalg.norm(nrm) > 1e-6 and np.linalg.norm(bis) > 1e-6:
                        nrm, bis = nrm / np.linalg.norm(nrm), bis / np.linalg.norm(bis)
                        side = np.cross(nrm, bis)
                        plane_pos, plane_gap = None, -1.0
                        for th in range(-20, 21, 2):
                            r = np.deg2rad(th)
                            cand = pos[parent] + bl * (np.cos(r) * bis + np.sin(r) * side)
                            g = gap(h, parent, cand, ignore=geminal)
                            if g > plane_gap + 1e-6:
                                plane_pos, plane_gap = cand, g
                        if plane_gap >= 1.2:
                            if plane_pos is not None and plane_gap > here + 1e-6:
                                coords[h] = plane_pos
                                pos[h] = plane_pos
                                moved += 1
                                moved_this_pass += 1
                            continue
                cos_t = float(np.dot(v / bl, w))
                sin_t = float(np.sqrt(max(0.0, 1.0 - cos_t * cos_t)))
                e1, e2 = self._orthonormal_basis(w)
                best_pos, best_gap = None, here
                for phi in range(0, 360, 20):
                    r = np.deg2rad(phi)
                    d_vec = cos_t * w + sin_t * (np.cos(r) * e1 + np.sin(r) * e2)
                    cand = pos[parent] + bl * d_vec
                    gem_cand = min((float(np.linalg.norm(cand - pos[j]))
                                    for j in gem_h), default=float("inf"))
                    if gem_cand < min(gem_now, 1.4) - 1e-6:
                        continue
                    g = gap(h, parent, cand, ignore=geminal)
                    if g > best_gap + 1e-6:
                        best_pos, best_gap = cand, g
                # Improving a hopeless site is not worth it: a hydrogen that
                # still cannot clear 1.2 A anywhere on its cone is left where
                # it was, so this never turns one bad contact into a different
                # one.
                if best_gap < 1.2:
                    best_pos = None
                if best_pos is not None:
                    coords[h] = best_pos
                    pos[h] = best_pos
                    moved += 1
                    moved_this_pass += 1
            if not moved_this_pass:
                break
        # A pair of caps from the two layers can land on top of each other,
        # and no azimuth helps because each is the other's obstacle. One of
        # them is redundant: drop it and let the parity repair that follows
        # settle the electron count.
        hydrogens = [i for i, sp in enumerate(species) if sp == "H"]
        caps = set(capped_h_indices)
        drop = set()
        for h in hydrogens:
            if h in drop:
                continue
            for g in hydrogens:
                if g <= h or g in drop:
                    continue
                if float(np.linalg.norm(pos[h] - pos[g])) < 0.9:
                    if h not in caps and g not in caps:
                        # Two parent hydrogens: the crystal's own geometry,
                        # never ours to delete. Idealised models (78, 843) put
                        # bay H of neighbouring rings 0.5-0.7 A apart, and
                        # dropping one left its carbon bare. True duplicates of
                        # one parent H are removed by _dedupe_superimposed_atoms.
                        continue
                    # Prefer to drop a cap over a hydrogen the parent had.
                    drop.add(g if g in caps or h not in caps else h)
        if drop:
            keep = [i for i in range(len(species)) if i not in drop]
            species[:] = [species[i] for i in keep]
            coords[:] = [coords[i] for i in keep]
            remap = {old_i: new_i for new_i, old_i in enumerate(keep)}
            capped_h_indices[:] = [remap[i] for i in capped_h_indices if i in remap]
            # The caller keeps a parallel per-atom flag list; it has to shrink
            # with the atoms or every index after the drop refers to the wrong
            # one - the second layer would then be built from a mislabelled
            # cap set.
            if capped_h_flags is not None:
                capped_h_flags[:] = [capped_h_flags[i] for i in keep]
            print(f"  -> COF caps: dropped {len(drop)} capping H placed on top "
                  f"of another hydrogen.")

        if moved:
            print(f"  -> COF caps: swung {moved} capping H clear of a close "
                  f"contact.")

    def _fix_terminal_cap_geometry(self, species, coords, capped_h_indices):
        """COF-only: give a cap on a TERMINAL sp2 atom its 120 degree angle.

        enforce_sp2_capped_h_geometry derives the sp2 direction from the
        parent's two heavy neighbours, so it skips exactly the atoms a cut
        creates: an aldimine nitrogen left holding a single C=N. The generic
        cappers aim the new hydrogen straight along the severed bond, which is
        180 degrees from the anchor - 1223 came back with twelve linear
        C=N-H. Route those caps through the planarizer, which places them in
        one of the two sp2 slots of the conjugated plane.

        Only a genuine double bond qualifies: a terminal atom whose single
        bond is long is a real tetrahedral -CH3 or -NH2 and must keep its
        109 degree geometry. A cap is left where it was if moving it would
        put it inside 1.5 A of something it was previously clear of, because
        a correct angle is not worth a manufactured clash.
        """
        if not capped_h_indices:
            return
        n = len(species)
        pos = [np.asarray(c, dtype=float) for c in coords]

        def bonded_heavy(idx):
            out = []
            for j in range(n):
                if j == idx or species[j] == "H":
                    continue
                d = float(np.linalg.norm(pos[idx] - pos[j]))
                if self.is_valid_bond(species[idx], species[j], d):
                    out.append((j, d))
            return out

        targets = {}
        sp3_targets = {}
        for h in capped_h_indices:
            if not (0 <= h < n) or species[h] != "H":
                continue
            parent, best = None, float("inf")
            for j in range(n):
                if species[j] == "H":
                    continue
                d = float(np.linalg.norm(pos[h] - pos[j]))
                if self.is_valid_bond("H", species[j], d) and d < best:
                    best, parent = d, j
            if parent is None or species[parent] not in ("C", "N"):
                continue
            heavy = bonded_heavy(parent)
            if len(heavy) != 1:
                continue
            anchor, anchor_d = heavy[0]
            if species[parent] == "C" and self._severed_alkyne_terminus(parent, anchor, species, coords):
                # sp, not sp2: the C#C-H cap stays on the triple-bond axis.
                continue
            order = self._terminal_bond_order(
                species[parent], species[anchor], anchor_d, self._length_scale()
            )
            if order >= 2:
                targets.setdefault(parent, []).append(h)
            elif order == 1:
                sp3_targets.setdefault((parent, anchor), []).append(h)

        moved = sorted({h for hs in targets.values() for h in hs}
                       | {h for hs in sp3_targets.values() for h in hs})
        if not moved:
            return

        def clearance(h_idx, parent_idx):
            return min(
                (
                    float(np.linalg.norm(
                        np.asarray(coords[h_idx], dtype=float)
                        - np.asarray(coords[j], dtype=float)
                    ))
                    for j in range(len(species))
                    if j != h_idx and j != parent_idx
                ),
                default=float("inf"),
            )

        def bonded_heavy_set(h_idx):
            hp = np.asarray(coords[h_idx], dtype=float)
            return frozenset(
                j for j in range(len(species))
                if species[j] != "H"
                and self.is_valid_bond(
                    species[j], "H",
                    float(np.linalg.norm(np.asarray(coords[j], dtype=float) - hp)),
                )
            )

        parent_of = {h: p for p, hs in targets.items() for h in hs}
        parent_of.update({h: p for (p, _a), hs in sp3_targets.items() for h in hs})
        before = {h: (np.array(coords[h], dtype=float), clearance(h, parent_of[h]),
                      bonded_heavy_set(h))
                  for h in moved}
        if targets:
            self._planarize_conjugated_caps(species, coords, list(targets.items()))
        for (parent, anchor), caps in sp3_targets.items():
            self._tetrahedralize_terminal_caps(species, coords, parent, anchor, caps)
        # Accept or reject a whole group at once. Reverting one hydrogen of a
        # rebuilt methyl and keeping its siblings leaves the group half on the
        # new cone and half on the old directions: in 1015 that put two of them
        # 0.60 A apart, and the superimposed-atom pass then deleted one, so the
        # carbon ended up with two hydrogens.
        #
        # A group is rejected if any of its hydrogens would sit closer than
        # 0.9 A to something (that pass would eat it), would come inside 1.5 A
        # of something it was previously clear of, or would end up bonded to a
        # different set of heavy atoms than before - a hydrogen between two
        # heavy atoms belongs to the nearer one by this routine's reckoning but
        # may be bonded to both.
        groups = [list(hs) for hs in targets.values()]
        groups += [list(hs) for hs in sp3_targets.values()]
        for group in groups:
            reject = False
            for h in group:
                old_pos, old_clear, old_bonds = before[h]
                new_clear = clearance(h, parent_of[h])
                if new_clear < 0.90 or (new_clear < 1.5 and new_clear < old_clear):
                    reject = True
                    break
                if bonded_heavy_set(h) != old_bonds:
                    reject = True
                    break
            if reject:
                for h in group:
                    coords[h] = before[h][0]

    def _tetrahedralize_terminal_caps(self, species, coords, parent, anchor, caps):
        """COF-only: rebuild an sp3 terminal group (-CH3, -CH2-, -NH2).

        Severing an aryl-aryl bond leaves a carbon that gets three capping
        hydrogens. The cone search aims the first one straight along the
        broken bond and then drops the other two wherever they fit, which
        gives C-C-H angles of 94/94/180 degrees and H...H down to 1.37 A
        against the 1.78 A of a real methyl - a self-inflicted clash in every
        such cap. Place them on the proper tetrahedral cone instead: 109.47
        degrees from the anchor bond, evenly spaced in azimuth, staggered
        against the anchor's own substituent.

        Hydrogens the parent already carried are left where they are and
        simply claim the slot they are nearest to, so only caps move.
        """
        p = np.asarray(coords[parent], dtype=float)
        a = np.asarray(coords[anchor], dtype=float)
        w = a - p
        nw = np.linalg.norm(w)
        if nw < 1e-8:
            return
        w = w / nw
        e1, e2 = self._orthonormal_basis(w)

        native = []
        for j, spj in enumerate(species):
            if spj != "H" or j in caps:
                continue
            d = float(np.linalg.norm(p - np.asarray(coords[j], dtype=float)))
            if self.is_valid_bond(species[parent], "H", d):
                native.append(j)

        # Azimuth reference. A hydrogen the parent already carried anchors the
        # frame, so the new caps land a full 120 degrees away from where it
        # actually sits: these parents come from distorted CIFs whose own C-H
        # is nowhere near the ideal cone, and fitting the caps to an ideal
        # tetrahedron while ignoring the native H put one of them 0.99 A from
        # it in 29. With no native H, stagger against the anchor's substituent
        # instead.
        ref = None
        if native:
            ref = np.asarray(coords[native[0]], dtype=float) - p
        else:
            for j, spj in enumerate(species):
                if j in (parent, anchor) or spj == "H":
                    continue
                d = float(np.linalg.norm(a - np.asarray(coords[j], dtype=float)))
                if self.is_valid_bond(species[anchor], spj, d):
                    ref = -(np.asarray(coords[j], dtype=float) - a)
                    break
        if ref is not None:
            perp = ref - np.dot(ref, w) * w
            if np.linalg.norm(perp) > 1e-8:
                e1 = perp / np.linalg.norm(perp)
                e2 = np.cross(w, e1)

        ct, st = np.cos(np.deg2rad(109.47)), np.sin(np.deg2rad(109.47))
        slots = [
            ct * w + st * (np.cos(np.deg2rad(phi)) * e1 + np.sin(np.deg2rad(phi)) * e2)
            for phi in (0.0, 120.0, 240.0)
        ]

        # Track slots by index: list.remove on numpy arrays compares
        # element-wise and raises "truth value of an array is ambiguous".
        free = list(range(len(slots)))
        for j in native:
            v = np.asarray(coords[j], dtype=float) - p
            nv = np.linalg.norm(v)
            if nv < 1e-8 or not free:
                continue
            v = v / nv
            best = max(free, key=lambda k: float(np.dot(v, slots[k])))
            free.remove(best)

        for h, direction in zip(caps, [slots[k] for k in free]):
            bl = float(np.linalg.norm(np.asarray(coords[h], dtype=float) - p))
            if not (0.7 < bl < 1.3):
                bl = self.cap_bond_length(species[parent])
            coords[h] = p + bl * direction

    def _recap_after_dedupe(self, species, coords, capped_h_indices):
        """COF-only: cap whatever the duplicate drop just exposed.

        The superimposed-atom pass runs after all the capping, so an atom whose
        partner it removes is left short and nothing comes back for it. 525's
        minimized fragment ended with an -NH where the severed C-N calls for
        -NH2, because the hydrogen that would have been its second cap was one
        of the three duplicates dropped a step earlier.
        """
        flags = [False] * len(species)
        for i in capped_h_indices:
            if 0 <= i < len(species):
                flags[i] = True
        self._cap_severed_double_bond_sites(species, coords, flags)
        self._cap_open_oxygens(species, coords, flags)
        new_idx = [i for i, f in enumerate(flags) if f and species[i] == "H"]
        return species, coords, new_idx

    def _oxygen_protonated(self, idx, species, coords):
        """COF-only: only a hydrogen actually bonded to this oxygen counts.

        The base test takes any hydrogen within 1.5 A as proof, which is fine
        for a carboxylate, where the two oxygens sit 2.2 A apart, but wrong for
        a ketal. 256 has carbons carrying two oxygens 2.47 A apart: capping the
        first put its hydrogen about 1.5 A from the second, so the second was
        read as protonated and left bare. Four oxygens in its fragment and two
        in its linker came out that way.
        """
        if species[idx] != "O":
            return False
        opos = np.asarray(coords[idx], dtype=float)
        for j, spj in enumerate(species):
            if spj != "H":
                continue
            d = float(np.linalg.norm(opos - np.asarray(coords[j], dtype=float)))
            if self.is_valid_bond("O", "H", d):
                return True
        return False

    def _carries_hydrogen(self, idx, species, coords):
        """COF-only: ask this class's own bond perception, not a fixed cutoff.

        The base test calls a C-H bond only up to 1.20 A while is_valid_bond
        accepts one out to 1.34. 215 writes its aromatic C-H at 1.204 A, so
        every one of them fell in the gap: the carbon looked bare, got a second
        hydrogen, and that hydrogen landed inside the neighbouring aromatic
        bond - eight atoms bonded to two carbons at once, in a parent that has
        no over-coordinated atom of its own.
        """
        pos = np.asarray(coords[idx], dtype=float)
        sp = species[idx]
        for j, spj in enumerate(species):
            if spj != "H" or j == idx:
                continue
            d = float(np.linalg.norm(pos - np.asarray(coords[j], dtype=float)))
            if self.is_valid_bond(sp, "H", d):
                return True
        return False

    def _place_cap_h(self, parent_idx, base_vec, bl, species, coords, capped_h_flags):
        """COF-only: place through the relaxing helper, which demands real
        clearance from neighbouring heavy atoms before it accepts a site."""
        return self._place_capping_h_relaxing(parent_idx, base_vec, bl,
                                              species, coords,
                                              capped_h_flags=capped_h_flags)

    def _place_capping_h_relaxing(self, parent_idx, base_vec, bl, species, coords,
                                  capped_h_flags=None):
        """Place one capping H, easing the clearance demand until it fits.

        Every capping loop here asked for 1.5 A of room and gave up silently
        when there was none, so a terminal atom needing three hydrogens often
        got two: 18 of the mis-capped sites across the outlier set are a methyl
        left with one hydrogen missing. An H at 1.2 A from its neighbour is
        tight but still a better model than a valence hole.
        """
        # The heavy-atom clearance travels with the hydrogen clearance. Its
        # default of 0.9 A lets a cap land closer to a carbon than a C-H bond
        # is long: 215 and 409 both had capping hydrogens sitting 0.98-1.13 A
        # from a second carbon, bonded to two atoms at once, even though
        # neither parent has an over-coordinated atom of its own.
        for mhh, mheavy in ((1.5, 1.6), (1.2, 1.4), (1.0, 1.2)):
            before = len(species)
            self.place_capping_h(parent_idx, base_vec, bl, species, coords,
                                 min_hh=mhh, min_heavy=mheavy,
                                 capped_h_flags=capped_h_flags)
            if len(species) > before:
                return True
        return False

    def _drop_clipped_ring_stubs(self, species, coords, capped_h_flags=None):
        """COF-only: remove ring atoms the fragment boundary left hanging.

        Carving a patch out of a fused sheet has to break rings. A ring carbon
        that keeps two ring neighbours is fine - it becomes an ordinary
        aromatic C-H. A ring atom left with ONE heavy neighbour is a stub:
        a ring NITROGEN there came back as -C=N-H (663 had five, 662 two), and
        a ring CARBON there came back as a methyl - 823's fused ZnPc sheet had
        twelve -CH3 on its edge, a group no fully sp2 parent contains. Dropping
        the stub and letting its neighbour take the hydrogen instead gives
        that edge the same aromatic chemistry as the rest of the patch.

        Membership is decided on the periodic parent, so only genuine ring
        atoms qualify. Excluded: a nitrogen severed by a linkage rule (imine,
        azine) sits outside every ring, and a nitrile, amine, methyl or
        methoxy is terminal in the parent to begin with - all untouched. A
        carbon stub is only dropped when its remaining neighbour is itself a
        parent ring atom, so a ring carbon clipped down to its exocyclic
        substituent is left alone rather than orphaning that substituent.
        Repeats until stable, since removing one stub can expose another.

        Returns the original indices of the atoms kept, in order, or None when
        nothing was dropped - callers holding index maps into this fragment
        must remap them.
        """
        if getattr(self, "_had_linkage_cuts", False):
            # Linkage-derived blocks carry their partner atoms by design.
            return None
        struct = getattr(self, "_parent_struct", None)
        if struct is None or not species:
            return None
        ring_sites = self._parent_ring_sites(struct, ("C", "N", "O", "S"))
        if not ring_sites:
            return None

        n_hetero = n_carbon = 0
        orig = list(range(len(species)))
        while True:
            pos = [np.asarray(c, dtype=float) for c in coords]

            def heavy_nbrs(i):
                return [j for j, spj in enumerate(species)
                        if j != i and spj != "H"
                        and self.is_valid_bond(species[i], spj,
                                               float(np.linalg.norm(pos[i] - pos[j])))]

            drop = set()
            for i, sp in enumerate(species):
                if sp not in ("C", "N", "O", "S"):
                    continue
                hv = heavy_nbrs(i)
                if len(hv) > 1:
                    continue
                if not self._is_parent_ring_site(struct, pos[i], ring_sites):
                    continue
                if sp == "C":
                    if len(hv) != 1 or not self._is_parent_ring_site(
                            struct, pos[hv[0]], ring_sites):
                        continue
                    n_carbon += 1
                else:
                    n_hetero += 1
                drop.add(i)
                for j, spj in enumerate(species):
                    if spj == "H" and self.is_valid_bond(
                        sp, "H", float(np.linalg.norm(pos[i] - pos[j]))
                    ):
                        drop.add(j)
            if not drop:
                break

            keep = [i for i in range(len(species)) if i not in drop]
            species[:] = [species[i] for i in keep]
            coords[:] = [coords[i] for i in keep]
            if capped_h_flags is not None:
                capped_h_flags[:] = [capped_h_flags[i] for i in keep]
            orig = [orig[i] for i in keep]

        if n_hetero:
            print(f"  -> COF edge: dropped {n_hetero} clipped ring heteroatom(s) "
                  f"(and their H); the carbons take capping H instead.")
        if n_carbon:
            print(f"  -> COF edge: dropped {n_carbon} clipped ring carbon stub(s) "
                  f"(would have been -CH3); their neighbours take capping H instead.")
        return orig if (n_hetero or n_carbon) else None

    def _parent_ring_sites(self, struct, elements, max_ring=8):
        """Fractional coordinates of every atom of `elements` that sits in a ring.

        Computed on the periodic parent, where nothing is missing a neighbour,
        and returned as wrapped fractional coordinates so a supercell atom can
        be matched back to it whatever image it came from.
        """
        from collections import deque

        def sym(i):
            try:
                return struct[i].specie.symbol
            except Exception:
                return max(struct[i].species.items(), key=lambda kv: kv[1])[0].symbol

        nbrs = {}
        for i in range(len(struct)):
            if sym(i) == "H":
                continue
            out = []
            for nb in struct.get_neighbors(struct[i], 2.4):
                j = int(nb.index)
                if sym(j) == "H":
                    continue
                if self.is_valid_bond(sym(i), sym(j), float(nb.nn_distance)):
                    out.append(j)
            nbrs[i] = out

        ring_sites = set()
        for i, heavy in nbrs.items():
            if sym(i) not in elements or len(heavy) < 2:
                continue
            found = False
            for a in range(len(heavy)):
                for b in range(a + 1, len(heavy)):
                    src, dst = heavy[a], heavy[b]
                    seen = {i, src}
                    q = deque([(src, 1)])
                    while q and not found:
                        cur, dist = q.popleft()
                        if cur == dst:
                            found = True
                            break
                        if dist >= max_ring - 1:
                            continue
                        for nxt in nbrs.get(cur, ()):
                            if nxt in seen:
                                continue
                            seen.add(nxt)
                            q.append((nxt, dist + 1))
                    if found:
                        break
                if found:
                    break
            if found:
                ring_sites.add(i)
        return {
            tuple(np.round(np.mod(np.asarray(struct[i].frac_coords, dtype=float), 1.0), 2))
            for i in ring_sites
        }

    @staticmethod
    def _is_parent_ring_site(struct, cart, ring_sites, tol=0.02):
        """Does this Cartesian position sit on one of those parent sites?"""
        if not ring_sites:
            return False
        f = np.mod(np.asarray(struct.lattice.get_fractional_coords(cart), dtype=float), 1.0)
        key = tuple(np.round(f, 2))
        if key in ring_sites:
            return True
        for other in ring_sites:
            d = np.abs(f - np.asarray(other))
            d = np.minimum(d, 1.0 - d)
            if float(np.max(d)) < tol:
                return True
        return False

    def _parent_frac_coords(self):
        """Cache this structure's parent fractional coordinates and symbols.

        Mirrors the `_length_scale_value` caching pattern (computed once per
        `self._parent_struct` identity, reused after that) since a single
        capping/parity pass can query many atoms' real parent degree.
        """
        struct = getattr(self, "_parent_struct", None)
        cached = getattr(self, "_parent_frac_coords_cache", None)
        if cached is not None and cached[0] is struct:
            return cached[1], cached[2]
        fracs, syms = None, None
        if struct is not None:
            fracs = np.array([site.frac_coords for site in struct], dtype=float)

            def _sym(site):
                try:
                    return site.specie.symbol
                except Exception:
                    return max(site.species.items(), key=lambda kv: kv[1])[0].symbol

            syms = [_sym(site) for site in struct]
        self._parent_frac_coords_cache = (struct, fracs, syms)
        return fracs, syms

    def _parent_index_for_position(self, cart_coord, tol=0.25):
        """Map a fragment atom's unwrapped Cartesian coordinate back to the
        site index it came from in the periodic parent structure.

        Heavy-atom coordinates are never moved after the initial unwrap, so
        `fragment_cart_coord == parent_cart_coord + lattice_vector` holds
        exactly at capping time - the same invariant `_parent_ring_heteroatoms`
        / `_is_parent_ring_heteroatom` already rely on for ring-membership
        lookup. `tol` is a fractional-coordinate (Chebyshev) tolerance,
        matching `_is_parent_ring_heteroatom`'s own convention. Returns None
        when `self._parent_struct` is unset or no parent site matches closely
        enough (e.g. this position is itself a capping hydrogen with no
        periodic image of its own).
        """
        struct = getattr(self, "_parent_struct", None)
        if struct is None:
            return None
        fracs, _syms = self._parent_frac_coords()
        if fracs is None or len(fracs) == 0:
            return None
        f = np.mod(struct.lattice.get_fractional_coords(np.asarray(cart_coord, dtype=float)), 1.0)
        delta = fracs - f
        delta -= np.round(delta)
        # Compare in ANGSTROM, not in fractional units. A fixed fractional
        # tolerance is a different physical distance on every axis of every
        # structure: 0.02 was 0.065 A along 1050's 3.29 A stacking axis but
        # 0.55 A along its 27.29 A in-plane axis, and up to 0.97 A across the
        # outlier set - wide enough to match a neighbouring site.
        cart = delta @ np.asarray(struct.lattice.matrix, dtype=float)
        dists = np.linalg.norm(cart, axis=1)
        idx = int(np.argmin(dists))
        if float(dists[idx]) < tol:
            return idx
        return None

    def _real_parent_heavy_degree(self, cart_coord, tol=0.25, bond_r=2.4):
        """True heavy-atom coordination number of the parent-structure site
        this fragment atom came from - its degree in the infinite periodic
        framework, before any bond was cut for fragmentation.

        This is the ground truth `_cap_open_oxygens`, `_cap_severed_double_
        bond_sites` and the parity-repair add/remove logic were missing:
        each only ever reasons from the fragment's own local connectivity,
        so none of them can tell a naturally low-coordinate atom (real degree
        == fragment degree, nothing was cut here) from a genuine cut site
        (real degree > fragment degree; the difference is exactly the number
        of severed bonds). Returns None when this position has no parent
        match (e.g. a capping hydrogen) or `self._parent_struct` is unset, so
        every caller can cleanly fall back to its previous, parent-unaware
        behaviour.
        """
        struct = getattr(self, "_parent_struct", None)
        if struct is None:
            return None
        pidx = self._parent_index_for_position(cart_coord, tol=tol)
        if pidx is None:
            return None
        _fracs, syms = self._parent_frac_coords()
        sym_i = syms[pidx]
        if sym_i == "H":
            return None
        count = 0
        for nb in struct.get_neighbors(struct[pidx], bond_r):
            j = int(nb.index)
            sym_j = syms[j]
            if sym_j == "H":
                continue
            if self.is_valid_bond(sym_i, sym_j, float(nb.nn_distance)):
                count += 1
        return count

    def _fragment_heavy_degree(self, idx, species, coords):
        """Heavy-atom coordination number of atom `idx` in the CURRENT
        fragment's own local connectivity - the counterpart to
        `_real_parent_heavy_degree` needed to compute a real-vs-local gap."""
        sp = species[idx]
        pos = np.asarray(coords[idx], dtype=float)
        count = 0
        for j, spj in enumerate(species):
            if j == idx or spj == "H":
                continue
            d = float(np.linalg.norm(pos - np.asarray(coords[j], dtype=float)))
            if self.is_valid_bond(sp, spj, d):
                count += 1
        return count

    def _dedupe_superimposed_atoms(self, species, coords, capped_h_indices, label="", tol=0.85):
        """Drop atoms that sit on top of another atom.

        Assembling a COF fragment can emit the same atom twice: a carried-over
        heteroatom that the 0.1 A guard in coffragmentor does not recognise as
        already present, a linker image placed at a site an earlier image
        already filled, or a dimer layer overlapping the layer it was built
        from. The duplicates land 0.15-0.7 A apart - far below any real bond -
        so they show up as hydrogens with two bonds and carbons with six, and
        because each copy carries its own electrons they also flip the parity
        that fix_odd_electron_multiplicity is about to repair. Removing them
        here, before that repair, fixes both symptoms at once.

        A heavy atom always wins over a hydrogen sitting on it, so a real atom
        is never discarded in favour of a stray cap. The 0.85 A default sits
        below every real bond in this chemistry - the shortest is O-H at about
        0.96 A - and above the largest duplicate separation observed (0.75 A).

        Two atoms of DIFFERENT elements that close are a short bond, not a
        duplicate: every case this pass exists for - a heteroatom carried twice,
        a linker image on top of another, a dimer layer over its own source -
        puts the same element in both places. 209's hydroxyls are written with
        an O-H of 0.80 A, and the flat cutoff was deleting all six of them and
        leaving the oxygens bare. Across elements the bar drops to 0.50 A,
        below anything that can be a bond at all.
        """
        n = len(species)
        if n < 2:
            return species, coords, capped_h_indices
        co = np.asarray(coords, dtype=float)

        def h_anchor(k):
            # Nearest heavy atom within an X-H bond, or None.
            best, best_d = None, 1.3
            for m in range(n):
                if species[m] == "H" or m == k:
                    continue
                d = float(np.linalg.norm(co[k] - co[m]))
                if d < best_d:
                    best, best_d = m, d
            return best

        # Heavy atoms first, so a heavy/H overlap always keeps the heavy atom.
        order = sorted(range(n), key=lambda i: (species[i] == "H", i))
        dropped = set()
        for a_pos, i in enumerate(order):
            if i in dropped:
                continue
            for j in order[a_pos + 1:]:
                if j in dropped:
                    continue
                limit = tol if species[i] == species[j] else 0.50
                if float(np.linalg.norm(co[i] - co[j])) < limit:
                    if species[i] == species[j] == "H":
                        # Two H on DIFFERENT carbons are two atoms, however
                        # close the model draws them (78/843 bay H at 0.5-0.7
                        # A); a duplicate sits on the same, or a duplicated,
                        # heavy atom.
                        ai, aj = h_anchor(i), h_anchor(j)
                        if (ai is not None and aj is not None and ai != aj
                                and float(np.linalg.norm(co[ai] - co[aj])) >= tol):
                            continue
                    dropped.add(j)
        if not dropped:
            return species, coords, capped_h_indices
        keep = [i for i in range(n) if i not in dropped]
        remap = {old: new for new, old in enumerate(keep)}
        new_species = [species[i] for i in keep]
        new_coords = [np.array(coords[i], dtype=float) for i in keep]
        new_capped = [remap[i] for i in capped_h_indices if i in remap]
        print(f"QM-Fix [superimposed]: dropped {len(dropped)} duplicate atom(s) "
              f"from '{label}' (closest pair < {tol} A).")
        return new_species, new_coords, new_capped

    def _make_cof_qm_ready(self, species, coords, label="only_frag"):
        """COF-only QM-ready capper for standalone node/linker building blocks.
        Mirrors BaseFragmenter._make_qm_ready_linker (shared with MOF, left
        untouched) but additionally resolves severed-double-bond cut sites via
        _cap_severed_double_bond_sites before the generic open-oxygen pass.
        """
        species_copy = list(species)
        coords_copy = [np.array(c, dtype=float) for c in coords]
        capped_h_flags = [False] * len(species_copy)

        self._drop_clipped_ring_stubs(species_copy, coords_copy, capped_h_flags)
        self._cap_severed_double_bond_sites(species_copy, coords_copy, capped_h_flags)
        self._cap_open_oxygens(species_copy, coords_copy, capped_h_flags)

        capped_h_indices = [idx for idx, flag in enumerate(capped_h_flags) if flag and species_copy[idx] == "H"]
        self.optimize_capped_h_geometry_only(species_copy, coords_copy, capped_h_indices)
        self._relieve_cap_clashes(species_copy, coords_copy, capped_h_indices,
                                  capped_h_flags=capped_h_flags)

        species_copy, coords_copy, capped_h_indices = self.fix_odd_electron_multiplicity(
            species_copy, coords_copy, capped_h_indices, label=label
        )
        return FragmentResult(species=species_copy, coords=coords_copy,
                              capped_h=list(capped_h_indices))

    def _prune_duplicate_cof_helper_files(self, out_dir, decimals=1):
        seen = {}
        removed = 0
        for old in sorted(Path(out_dir).glob("*.xyz")):
            try:
                key = MOFFragmenter._xyz_unique_key(old, decimals=decimals)
            except Exception:
                key = None
            if key is None:
                continue
            if key in seen:
                # Another worker may prune the same duplicate concurrently; the
                # file already being gone is the outcome we wanted anyway.
                try:
                    old.unlink()
                except FileNotFoundError:
                    continue
                removed += 1
            else:
                seen[key] = old
        return removed

    def _export_coffragmentor_library(self, result, stem):
        # Always populate self.extracted_linkers
        linkers_coll = getattr(result, "linkers", [])
        sbus = list(linkers_coll) if linkers_coll is not None else []
        for sbu in sbus:
            mol = getattr(sbu, "molecule", None)
            if mol is not None:
                sp = [str(x) for x in mol.species]
                co = [np.array(c, dtype=float) for c in mol.cart_coords]
                orig_indices = getattr(sbu, "indices", None)
                sp, co = self._clean_linker_molecule(sp, co, orig_indices=orig_indices)
                if sp:
                    if not hasattr(self, "extracted_linkers"):
                        self.extracted_linkers = []
                    key = self._chemical_identity_key(sp, co)
                    if not any(self._chemical_identity_key(x[0], x[1]) == key for x in self.extracted_linkers):
                        self.extracted_linkers.append((sp, co))

        # Always populate self.extracted_nodes (same treatment as linkers, kept
        # separate so raw cof_nodes_lib/ exports below are unaffected).
        nodes_coll = getattr(result, "nodes", [])
        sbus_n = list(nodes_coll) if nodes_coll is not None else []
        for sbu in sbus_n:
            mol = getattr(sbu, "molecule", None)
            if mol is not None:
                sp = [str(x) for x in mol.species]
                co = [np.array(c, dtype=float) for c in mol.cart_coords]
                orig_indices = getattr(sbu, "indices", None)
                sp, co = self._clean_linker_molecule(sp, co, orig_indices=orig_indices)
                if sp:
                    if not hasattr(self, "extracted_nodes"):
                        self.extracted_nodes = []
                    key = self._chemical_identity_key(sp, co)
                    if not any(self._chemical_identity_key(x[0], x[1]) == key for x in self.extracted_nodes):
                        self.extracted_nodes.append((sp, co))

        node_dir = Path("cof_nodes_lib")
        linker_dir = Path("cof_linkers_lib")
        node_dir.mkdir(exist_ok=True)
        linker_dir.mkdir(exist_ok=True)
        file_stem = MOFFragmenter._safe_name(stem)

        for collection, out_dir in ((getattr(result, "nodes", []), node_dir), (getattr(result, "linkers", []), linker_dir)):
            self._prune_duplicate_cof_helper_files(out_dir)
            if any(out_dir.glob(f"{file_stem}_*.xyz")):
                continue

            existing_keys = set()
            for old in out_dir.glob("*.xyz"):
                try:
                    key = MOFFragmenter._xyz_unique_key(old, decimals=1)
                except Exception:
                    key = None
                if key is not None:
                    existing_keys.add(key)

            sbus = list(collection) if collection is not None else []
            seen = set(existing_keys)
            out_idx = 0
            for sbu in sbus:
                mol = getattr(sbu, "molecule", None)
                if mol is None:
                    continue
                
                sp = [str(x) for x in mol.species]
                co = [np.array(c, dtype=float) for c in mol.cart_coords]
                orig_indices = getattr(sbu, "indices", None)
                if out_dir == linker_dir:
                    sp, co = self._clean_linker_molecule(sp, co, orig_indices=orig_indices)
                    if not sp:
                        continue

                key = self._chemical_identity_key(sp, co)
                if key in seen:
                    continue
                seen.add(key)
                out = out_dir / f"{file_stem}_{out_idx:02d}.xyz"
                while out.exists():
                    out_idx += 1
                    out = out_dir / f"{file_stem}_{out_idx:02d}.xyz"
                Molecule(sp, co).to(filename=str(out), fmt="xyz")
                out_idx += 1

    def _export_cof_component_library(self, species, coords, stem, kind, orig_indices=None):
        if kind == "linker":
            sp_clean, co_clean = self._clean_linker_molecule(species, coords, orig_indices=orig_indices)
            if sp_clean:
                if not hasattr(self, "extracted_linkers"):
                    self.extracted_linkers = []
                key = self._chemical_identity_key(sp_clean, co_clean)
                if not any(self._chemical_identity_key(x[0], x[1]) == key for x in self.extracted_linkers):
                    self.extracted_linkers.append((sp_clean, co_clean))
        elif kind == "node":
            sp_clean, co_clean = self._clean_linker_molecule(species, coords, orig_indices=orig_indices)
            if sp_clean:
                if not hasattr(self, "extracted_nodes"):
                    self.extracted_nodes = []
                key = self._chemical_identity_key(sp_clean, co_clean)
                if not any(self._chemical_identity_key(x[0], x[1]) == key for x in self.extracted_nodes):
                    self.extracted_nodes.append((sp_clean, co_clean))

        out_dir = Path("cof_nodes_lib") if kind == "node" else Path("cof_linkers_lib")
        out_dir.mkdir(exist_ok=True)
        file_stem = MOFFragmenter._safe_name(stem)

        self._prune_duplicate_cof_helper_files(out_dir)
        if any(out_dir.glob(f"{file_stem}_*.xyz")):
            return False

        existing_keys = set()
        for old in out_dir.glob("*.xyz"):
            try:
                key = MOFFragmenter._xyz_unique_key(old, decimals=1)
            except Exception:
                key = None
            if key is not None:
                existing_keys.add(key)

        if kind == "linker":
            species, coords = self._clean_linker_molecule(species, coords, orig_indices=orig_indices)
            if not species:
                return False

        key = MOFFragmenter._species_coords_unique_key(species, coords, decimals=1)
        if key in existing_keys:
            return False

        out_idx = 0
        out = out_dir / f"{file_stem}_{out_idx:02d}.xyz"
        while out.exists():
            out_idx += 1
            out = out_dir / f"{file_stem}_{out_idx:02d}.xyz"

        Molecule(species, coords).to(filename=str(out), fmt="xyz")
        return True

    def _export_cof6_fallback_library(self, stem, comps, comp_id, center_node, comp_graph, unwrapped, sc_sym):
        try:
            node_comp = sorted(comps[center_node])
            node_sp = [sc_sym[i] for i in node_comp]
            node_co = [np.array(unwrapped[i], dtype=float) for i in node_comp]
            node_written = self._export_cof_component_library(node_sp, node_co, stem, "node")

            linker_written = False
            neigh = sorted(comp_graph.get(center_node, set()))
            for lk in neigh:
                if lk == center_node:
                    continue
                comp = sorted(comps[lk])
                lsp = [sc_sym[i] for i in comp]
                lco = [np.array(unwrapped[i], dtype=float) for i in comp]
                if self._export_cof_component_library(lsp, lco, stem, "linker", orig_indices=comp):
                    linker_written = True
                    break

            if node_written or linker_written:
                print("  -> COF helper fragments available in cof_nodes_lib/ and cof_linkers_lib/ (Path J6 fallback).")
        except Exception as exc:
            print(f"  COF helper fallback export failed: {exc}")

    def _try_export_coffragmentor_library(self, cif_path):
        try:
            from coffragmentor import COF
        except Exception as exc:
            print(f"  coffragmentor unavailable: {exc}")
            return False
        try:
            result = COF.from_cif(cif_path).fragment()
            self._report_linkage_recognition(result, cif_path)
        except Exception as exc:
            print(f"  coffragmentor library export failed: {exc}")
            return False

        nodes = getattr(result, "nodes", [])
        linkers = getattr(result, "linkers", [])
        # A framework can be built from ONE kind of building block, joined to
        # copies of itself: 187 is triazine rings bridged directly by vinylene,
        # so the cut yields nodes and no linker at all. That is a complete
        # decomposition, not a failed one, and it still has a node to export.
        if not nodes and not linkers:
            print("  coffragmentor found no node/linker set to export.")
            return False

        stem = Path(cif_path).stem
        self._export_coffragmentor_library(result, stem)
        print("  -> COF helper fragments available in cof_nodes_lib/ and cof_linkers_lib/.")
        return True

    def _try_cof_graph_node_linker_fragment(self, cif_path, output_path, minimize=False):
        try:
            struct = Structure.from_file(cif_path, occupancy_tolerance=100.0)
            self._parent_struct = struct
            self._length_scale_value = None
        except Exception:
            return None

        dims = [max(1, int(np.ceil(28.0 / a))) for a in struct.lattice.abc]
        dims = [max(3, d) if a < 15.0 else d for d, a in zip(dims, struct.lattice.abc)]
        supercell = struct * dims

        def _site_symbol(site):
            try:
                return site.specie.symbol
            except Exception:
                return max(site.species.items(), key=lambda kv: kv[1])[0].symbol

        sc_sym = [_site_symbol(site) for site in supercell]
        all_neigh = supercell.get_all_neighbors(r=2.4)
        graph = [[] for _ in range(len(supercell))]
        for i, neighs in enumerate(all_neigh):
            si = sc_sym[i]
            ci = supercell[i].coords
            for n in neighs:
                j = n.index
                if j <= i:
                    continue
                d = np.linalg.norm(ci - n.coords)
                if self.is_valid_bond(si, sc_sym[j], d):
                    graph[i].append(j)
                    graph[j].append(i)

        cut_edges = []
        for i in range(len(supercell)):
            si = sc_sym[i]
            for j in graph[i]:
                if j <= i:
                    continue
                if {si, sc_sym[j]} == {"B", "O"}:
                    cut_edges.append((i, j))
        if not cut_edges:
            return None

        g2 = [set(nbs) for nbs in graph]
        for i, j in cut_edges:
            g2[i].discard(j)
            g2[j].discard(i)

        comp_id = [-1] * len(supercell)
        comps = []
        cid = 0
        for i in range(len(supercell)):
            if comp_id[i] != -1:
                continue
            q = deque([i])
            comp_id[i] = cid
            comp = {i}
            while q:
                u = q.popleft()
                for v in g2[u]:
                    if comp_id[v] == -1:
                        comp_id[v] = cid
                        comp.add(v)
                        q.append(v)
            comps.append(comp)
            cid += 1

        node_candidates = []
        for k, comp in enumerate(comps):
            ccount = sum(1 for x in comp if sc_sym[x] == "C")
            bcount = sum(1 for x in comp if sc_sym[x] == "B")
            if bcount >= 1 and ccount >= 6:
                node_candidates.append(k)
        if not node_candidates:
            return None

        comp_graph = {k: set() for k in range(len(comps))}
        for i, j in cut_edges:
            ci, cj = comp_id[i], comp_id[j]
            if ci != cj:
                comp_graph[ci].add(cj)
                comp_graph[cj].add(ci)

        ctr = supercell.lattice.get_cartesian_coords([0.5, 0.5, 0.5])
        def comp_center_cart(k):
            return np.mean([supercell[i].coords for i in comps[k]], axis=0)
        def comp_center_frac_mod1(k):
            fr = np.mean([np.array(supercell[i].frac_coords, dtype=float) for i in comps[k]], axis=0)
            return np.mod(fr, 1.0)

        center_node = min(node_candidates, key=lambda k: round(float(np.linalg.norm(comp_center_cart(k) - ctr)), 3))

        # Topology split: keep boroxine-like nodes for the stricter path below,
        # and use this graph fallback for other COF topologies (e.g., COF-66).
        cc0 = sum(1 for x in comps[center_node] if sc_sym[x] == "C")
        bb0 = sum(1 for x in comps[center_node] if sc_sym[x] == "B")
        oo0 = sum(1 for x in comps[center_node] if sc_sym[x] == "O")
        is_boroxine_like = (bb0 >= 2 and 4 <= cc0 <= 12 and oo0 <= 2)
        if is_boroxine_like:
            return None

        def linker_neighbors(node_comp_idx):
            return [k for k in comp_graph.get(node_comp_idx, set()) if k not in node_candidates]

        def lk_key(k):
            ccount = sum(1 for x in comps[k] if sc_sym[x] == "C")
            ocount = sum(1 for x in comps[k] if sc_sym[x] == "O")
            bcount = sum(1 for x in comps[k] if sc_sym[x] == "B")
            return (ocount, -bcount, ccount, len(comps[k]))

        center_linkers = linker_neighbors(center_node)
        if not center_linkers:
            return None

        layer_mode = getattr(self, "layer_mode", "auto")
        selected_nodes = [center_node]
        partner_vec = None
        if layer_mode != "monomer" and len(node_candidates) > 1:
            # choose second layer along shortest lattice axis using minimum-image
            # fractional center difference, to avoid in-plane partner mistakes.
            axis = int(np.argmin(np.array(struct.lattice.abc, dtype=float)))
            f0 = comp_center_frac_mod1(center_node)
            best = None
            best_key = None
            center_sig = (
                sum(1 for x in comps[center_node] if sc_sym[x] == "B"),
                sum(1 for x in comps[center_node] if sc_sym[x] == "C"),
            )
            for k in node_candidates:
                if k == center_node:
                    continue
                sig_k = (
                    sum(1 for x in comps[k] if sc_sym[x] == "B"),
                    sum(1 for x in comps[k] if sc_sym[x] == "C"),
                )
                if sig_k != center_sig:
                    continue
                fk = comp_center_frac_mod1(k)
                dfrac = fk - f0
                dfrac -= np.round(dfrac)
                dz = abs(float(dfrac[axis]))
                if dz < 1e-3:
                    continue
                dperp = float(np.linalg.norm(np.delete(dfrac, axis)))
                # Prefer same in-plane phase first, then nearest adjacent
                # layer along stacking axis (smallest non-zero dz).
                nlk = len([x for x in comp_graph.get(k, set()) if x not in node_candidates])
                cdist = float(np.linalg.norm(comp_center_cart(k) - ctr))
                key = (dperp, dz, cdist, -nlk)
                if best_key is None or key < best_key:
                    best_key = key
                    best = k
            if best is not None:
                selected_nodes.append(best)
                f_best = comp_center_frac_mod1(best)
                f_cent = comp_center_frac_mod1(center_node)
                dfrac = f_best - f_cent
                dfrac -= np.round(dfrac)
                partner_vec = np.array(supercell.lattice.get_cartesian_coords(dfrac), dtype=float)
                self.partner_vec = partner_vec

        # For normal dimer in graph fallback, build one complete monomer
        # (center node + all attached linkers), then place second monomer by
        # crystal layer vector. This avoids asymmetric second-layer growth.
        growth_nodes = selected_nodes
        if layer_mode != "monomer" and partner_vec is not None:
            growth_nodes = [center_node]

        keep_comps = set(growth_nodes)
        selected_linkers = []
        for nidx in growth_nodes:
            n_linkers = linker_neighbors(nidx)
            if not n_linkers:
                continue
            selected_linkers.extend(sorted(n_linkers))
            keep_comps |= set(n_linkers)

        if not selected_linkers:
            return None

        keep_atoms = set()
        for k in keep_comps:
            keep_atoms |= comps[k]

        # unwrap coordinates on full graph, then align kept components via cut edges
        sc_center_idx = min(comps[center_node], key=lambda i: round(float(np.linalg.norm(supercell[i].coords - ctr)), 3))
        unwrapped = [None] * len(supercell)
        unwrapped[sc_center_idx] = np.array(supercell[sc_center_idx].coords, dtype=float)
        q = deque([sc_center_idx])
        while q:
            i = q.popleft()
            ui = unwrapped[i]
            fi = np.array(supercell[i].frac_coords, dtype=float)
            for j in graph[i]:
                if unwrapped[j] is not None:
                    continue
                fj = np.array(supercell[j].frac_coords, dtype=float)
                dfrac = fj - fi
                dfrac -= np.round(dfrac)
                unwrapped[j] = ui + supercell.lattice.get_cartesian_coords(dfrac)
                q.append(j)
        for i in range(len(unwrapped)):
            if unwrapped[i] is None:
                unwrapped[i] = np.array(supercell[i].coords, dtype=float)

        lattice = np.array(supercell.lattice.matrix, dtype=float)
        comp_shift = {k: np.zeros(3) for k in keep_comps}
        comp_adj = {k: [] for k in keep_comps}
        for i, j in cut_edges:
            ci, cj = comp_id[i], comp_id[j]
            if ci in keep_comps and cj in keep_comps and ci != cj:
                comp_adj[ci].append((cj, i, j))
                comp_adj[cj].append((ci, j, i))

        seen_comp = set()
        # Align each selected node-layer subgraph from its own root so linker
        # images are correct for both dimer layers.
        root_order = [r for r in selected_nodes if r in keep_comps]
        if center_node in keep_comps and center_node not in root_order:
            root_order.insert(0, center_node)
        for root in root_order:
            if root in seen_comp:
                continue
            qcomp = deque([root])
            seen_comp.add(root)
            while qcomp:
                ca = qcomp.popleft()
                shift_a = comp_shift[ca]
                for cb, ia, ib in comp_adj.get(ca, []):
                    if cb in seen_comp:
                        continue
                    pa = np.array(unwrapped[ia], dtype=float) + shift_a
                    pb0 = np.array(unwrapped[ib], dtype=float)
                    best = None
                    bestd = float('inf')
                    for aa in (-1, 0, 1):
                        for bb in (-1, 0, 1):
                            for cc in (-1, 0, 1):
                                sh = aa * lattice[0] + bb * lattice[1] + cc * lattice[2]
                                d = float(np.linalg.norm(pa - (pb0 + sh)))
                                if d < bestd:
                                    bestd = d
                                    best = sh
                    comp_shift[cb] = best
                    seen_comp.add(cb)
                    qcomp.append(cb)

        for k in keep_comps:
            sh = comp_shift.get(k)
            if sh is None:
                continue
            for gi in comps[k]:
                if gi in keep_atoms:
                    unwrapped[gi] = np.array(unwrapped[gi], dtype=float) + sh

        # export helper node/linker from fallback decomposition
        stem = Path(cif_path).stem
        node_atoms = sorted(comps[center_node])
        node_sp = [sc_sym[i] for i in node_atoms]
        node_co = [np.array(unwrapped[i], dtype=float) for i in node_atoms]
        self._export_cof_component_library(node_sp, node_co, stem, "node")
        lk = sorted(selected_linkers)[0]
        lk_atoms = sorted(comps[lk])
        lk_sp = [sc_sym[i] for i in lk_atoms]
        lk_co = [np.array(unwrapped[i], dtype=float) for i in lk_atoms]
        self._export_cof_component_library(lk_sp, lk_co, stem, "linker", orig_indices=lk_atoms)

        ordered = sorted(keep_atoms)
        local = {gi: li for li, gi in enumerate(ordered)}
        species = [sc_sym[i] for i in ordered]
        coords = [np.array(unwrapped[i], dtype=float) for i in ordered]
        capped_h_flags = [False] * len(species)

        # cap boundary cuts to excluded components
        for u in ordered:
            li = local[u]
            su = species[li]
            if su == "H":
                continue
            for v in graph[u]:
                if v in keep_atoms:
                    continue
                vec = np.array(unwrapped[v], dtype=float) - np.array(unwrapped[u], dtype=float)
                self.place_capping_h(li, vec, self.cap_bond_length(su), species, coords, min_hh=1.5, capped_h_flags=capped_h_flags)

        # Minimized mode: ensure edge O/B stay and are capped if open.
        if minimize:
            heavy_idx = [i for i, sp in enumerate(species) if sp != "H"]
            hadj = {i: [] for i in heavy_idx}
            for a in range(len(heavy_idx)):
                i = heavy_idx[a]
                ci = np.array(coords[i], dtype=float)
                for b in range(a + 1, len(heavy_idx)):
                    j = heavy_idx[b]
                    d = float(np.linalg.norm(ci - np.array(coords[j], dtype=float)))
                    if self.is_valid_bond(species[i], species[j], d):
                        hadj[i].append(j)
                        hadj[j].append(i)
            target_valence = {"O": 2, "B": 3}
            for i in heavy_idx:
                sp = species[i]
                if sp not in target_valence:
                    continue
                if sp == "O" and self._oxygen_protonated(i, species, coords):
                    continue
                deficit = max(0, target_valence[sp] - len(hadj.get(i, [])))
                if sp == "B":
                    deficit = min(deficit, 2)
                if deficit <= 0:
                    continue
                base = np.zeros(3)
                if hadj.get(i):
                    c0 = np.array(coords[i], dtype=float)
                    for nb in hadj[i]:
                        base -= (np.array(coords[nb], dtype=float) - c0)
                else:
                    base = np.array([1.0, 0.0, 0.0])
                for _ in range(deficit):
                    self._place_capping_h_relaxing(i, base, self.cap_bond_length(sp), species, coords, capped_h_flags=capped_h_flags)

        # Enforce boron cap limit in this fallback path: at most 2 bonded H per B.
        remove_h = set()
        for i, sp in enumerate(species):
            if sp != "B":
                continue
            bpos = np.array(coords[i], dtype=float)
            h_nbs = []
            for j, sj in enumerate(species):
                if sj != "H" or j in remove_h:
                    continue
                d = float(np.linalg.norm(bpos - np.array(coords[j], dtype=float)))
                if self.is_valid_bond("B", "H", d):
                    h_nbs.append((d, j))
            if len(h_nbs) > 2:
                h_nbs.sort(key=lambda x: (round(x[0], 3), x[1]))
                for _, hj in h_nbs[2:]:
                    remove_h.add(hj)

        if remove_h:
            keep_idx = [i for i in range(len(species)) if i not in remove_h]
            species = [species[i] for i in keep_idx]
            coords = [coords[i] for i in keep_idx]
            capped_h_flags = [capped_h_flags[i] for i in keep_idx]

        capped_h_indices = [i for i, f in enumerate(capped_h_flags) if f and species[i] == "H"]
        self.optimize_capped_h_geometry_only(species, coords, capped_h_indices)
        _label = str(output_path or 'cof_fragment')
        species, coords, capped_h_indices = self.fix_odd_electron_multiplicity(species, coords, capped_h_indices, label=_label)

        # Normal dimer: preserve a complete monomer then place second copy at
        # the actual crystal layer vector to avoid one-sided linker loss.
        if layer_mode != "monomer" and partner_vec is not None:
            base_species = list(species)
            base_coords = [np.array(c, dtype=float) for c in coords]
            species = base_species + base_species
            coords = base_coords + [c + partner_vec for c in base_coords]

        # Keep principal connected layers only; remove stray far islands.
        if species:
            adj = [[] for _ in range(len(species))]
            for i in range(len(species)):
                ci = np.array(coords[i], dtype=float)
                for j in range(i + 1, len(species)):
                    d = float(np.linalg.norm(ci - np.array(coords[j], dtype=float)))
                    if self.is_valid_bond(species[i], species[j], d):
                        adj[i].append(j)
                        adj[j].append(i)
            vis = set()
            comps_local = []
            for i in range(len(species)):
                if i in vis:
                    continue
                q = deque([i])
                vis.add(i)
                comp = {i}
                while q:
                    u = q.popleft()
                    for v in adj[u]:
                        if v not in vis:
                            vis.add(v)
                            comp.add(v)
                            q.append(v)
                comps_local.append(comp)
            if len(comps_local) > 1:
                def ckey(comp):
                    node_ct = sum(1 for idx in comp if species[idx] in {"B", "O"})
                    return (node_ct, len(comp))
                ranked = sorted(comps_local, key=ckey, reverse=True)
                keep_n = 1 if layer_mode == "monomer" else 2
                keep = set().union(*ranked[:keep_n])
                species = [x for i, x in enumerate(species) if i in keep]
                coords = [x for i, x in enumerate(coords) if i in keep]

        if output_path:
            Molecule(species, coords).to(filename=output_path, fmt="xyz")
            print(f"  -> COF Path J (graph node+linker fallback combine).")
            print("  -> Helper fragments available in cof_nodes_lib/ and cof_linkers_lib/.")
            print(f"Final size: {len(species)} atoms")
            print(f"Saved: {output_path}")
        return FragmentResult(species=species, coords=coords,
                              capped_h=list(capped_h_indices))

    def _try_coffragmentor_node_linker_fragment(self, cif_path, output_path, minimize=False, single_linker=False):
        try:
            from coffragmentor import COF
        except Exception as exc:
            print(f"  coffragmentor unavailable: {exc}")
            return None
        try:
            struct = Structure.from_file(cif_path, occupancy_tolerance=100.0)
            self._parent_struct = struct
            self._length_scale_value = None
            result = COF.from_cif(cif_path).fragment()
            self._report_linkage_recognition(result, cif_path)
        except Exception as exc:
            print(f"  coffragmentor node+linker failed: {exc}")
            return None

        nodes = list(getattr(result, "nodes", []))
        linkers = list(getattr(result, "linkers", []))
        if not nodes:
            return None

        # Some frameworks are built from ONE kind of building block bonded
        # straight to copies of itself, with no second unit between them: 187
        # is triazine rings joined by vinylene bridges, so the cut gives two
        # identical C9H3N3 nodes and no linker. Bailing out here sent it to the
        # supercell fallback, where the porphyrin detector swallowed the whole
        # N-rich sheet and returned one 466-atom blob with no node or linker
        # export at all. The partner a node reaches for is then simply another
        # node, and everything below - image scoring, arm coverage, the merge -
        # works unchanged on that pool.
        single_block = not linkers
        # Other nodes are always candidates too: in 893 the Ni-porphyrin node
        # is imine-bonded to organic NODES, while the small linkers hang off
        # those, so a linkers-only pool found nothing and Path J gave up (the
        # fallback then lost the Ni). A node that is not bonded to the chosen
        # one scores zero attachments below and is never picked.
        partners = linkers + nodes
        if single_block:
            print("  -> COF single building block: the node bonds to copies of "
                  "itself, so its partner is another node.")

        self._export_coffragmentor_library(result, Path(cif_path).stem)

        center = struct.lattice.get_cartesian_coords([0.5, 0.5, 0.5])
        node = min(nodes, key=lambda sbu: round(float(np.linalg.norm(np.mean(sbu.molecule.cart_coords, axis=0) - center)), 3))
        node_sp = [str(x) for x in node.molecule.species]
        node_co = [np.array(c, dtype=float) for c in node.molecule.cart_coords]
        # NOTE: do NOT cap severed-double-bond sites here, before merging.
        # A node/linker cut atom that IS reconnected by the merge (its true
        # bonding partner is geometrically restored once both pieces are
        # placed at their correct relative positions) must be left alone;
        # capping it here independently of its partner creates two dead-end
        # groups (e.g. -NH2 and a -CH3-like stub) sitting next to each other
        # instead of one real bond. Only cap AFTER merging, when a genuinely
        # still-dangling atom (no reconnection happened) can be told apart
        # from a properly reconnected one by heavy-neighbor count.
        node_ctr = np.mean(node_co, axis=0)

        image_vectors = []
        for ia in (-1, 0, 1):
            for ib in (-1, 0, 1):
                for ic in (-1, 0, 1):
                    image_vectors.append(
                        ia * np.array(struct.lattice.matrix[0], dtype=float)
                        + ib * np.array(struct.lattice.matrix[1], dtype=float)
                        + ic * np.array(struct.lattice.matrix[2], dtype=float)
                    )

        def linker_image_score(linker, image_shift):
            lsp = [str(x) for x in linker.molecule.species]
            lco = [np.array(c, dtype=float) + image_shift for c in linker.molecule.cart_coords]
            attach_bonds = 0
            attach_sites = set()
            min_d = float("inf")
            for i, si in enumerate(node_sp):
                if si == "H":
                    continue
                for j, sj in enumerate(lsp):
                    if sj == "H":
                        continue
                    d = float(np.linalg.norm(node_co[i] - lco[j]))
                    min_d = min(min_d, d)
                    if self.is_valid_bond(si, sj, d):
                        attach_bonds += 1
                        attach_sites.add(i)
            lctr = np.mean(lco, axis=0)
            score = (attach_bonds, -min_d, -float(np.linalg.norm(lctr - node_ctr)))
            return score, attach_sites

        scored_images = []
        for idx, linker in enumerate(partners):
            for image_shift in image_vectors:
                # The node cannot be its own partner: the same SBU at zero
                # shift is the piece we already placed.
                if (linker is node
                        and float(np.linalg.norm(np.asarray(image_shift, dtype=float))) < 1e-6):
                    continue
                score, attach_sites = linker_image_score(linker, image_shift)
                if score[0] > 0:
                    scored_images.append((score, idx, linker, image_shift, attach_sites))
        if not scored_images:
            return None
        scored_images.sort(key=lambda x: tuple(round(v, 3) if isinstance(v, float) else v
                                               for v in x[0]), reverse=True)

        # Select one linker image per node ATTACHMENT SITE, not one per distinct
        # linker SBU. A symmetric COF can be built from a single symmetry-unique
        # linker that must be placed at every arm of the node - 411 is one
        # tris(aminophenyl)benzene strut serving all three arms of a
        # triformylphenol core. Keying on the linker index alone attached only
        # one copy, so the node came out with a single arm plugged in, and the
        # minimized variant (which keeps the first linker whole and trims the
        # rest) then had nothing left to trim and was dropped for zero size
        # reduction.
        seen_placements = set()
        covered_sites = set()
        selected_images = []
        for score, idx, linker, image_shift, attach_sites in scored_images:
            key = (idx, tuple(np.round(np.asarray(image_shift, dtype=float), 3)))
            if key in seen_placements:
                continue
            if attach_sites and attach_sites <= covered_sites:
                # This image only re-plugs arms that are already occupied.
                continue
            seen_placements.add(key)
            covered_sites |= attach_sites
            selected_images.append((score, linker, image_shift))

        def append_merged(species, coords, add_species, add_coords, tol=0.08):
            for sp, coord in zip(add_species, add_coords):
                c = np.array(coord, dtype=float)
                duplicate = False
                for i, old_sp in enumerate(species):
                    if old_sp != sp:
                        continue
                    if np.linalg.norm(np.array(coords[i], dtype=float) - c) <= tol:
                        duplicate = True
                        break
                if not duplicate:
                    species.append(sp)
                    coords.append(c)

        species = []
        coords = []
        append_merged(species, coords, node_sp, node_co)
        for i_img, (_, linker, image_shift) in enumerate(selected_images):
            lsp = [str(x) for x in linker.molecule.species]
            lco = [np.array(c, dtype=float) + image_shift for c in linker.molecule.cart_coords]
            # NOTE: do NOT cap here either, before merging — see note at the
            # node construction site above. The end of this linker that
            # attaches to our selected node will be reconnected by the merge;
            # only its true dangling end (if any) should ever get capped,
            # which the post-merge pass below can tell apart correctly.
            if minimize:
                if i_img == 0:
                    append_merged(species, coords, lsp, lco)
                elif single_linker:
                    # Large-node COFs: trimming the other arms to their first
                    # ring saves nothing when the linkers are already small and
                    # the node dominates the fragment. Drop them entirely and
                    # keep only the node plus one complete linker; the node's
                    # now-open attachment points are H-capped by the
                    # post-merge passes below.
                    continue
                else:
                    out_sp, out_co, out_fl = self._first_connected_ring_fragment(lsp, lco, node_sp, node_co)
                    if out_sp:
                        append_merged(species, coords, out_sp, out_co)
                    else:
                        append_merged(species, coords, lsp, lco)
            else:
                append_merged(species, coords, lsp, lco)

        capped_h_flags = [False] * len(species)

        # COF Path J edge completion for minimized mode:
        # keep edge O/B atoms and cap open valences by H.
        if minimize and species:
            heavy_idx = [i for i, sp in enumerate(species) if sp != "H"]
            hadj = {i: [] for i in heavy_idx}
            for a in range(len(heavy_idx)):
                i = heavy_idx[a]
                ci = np.array(coords[i], dtype=float)
                for b in range(a + 1, len(heavy_idx)):
                    j = heavy_idx[b]
                    d = float(np.linalg.norm(ci - np.array(coords[j], dtype=float)))
                    if self.is_valid_bond(species[i], species[j], d):
                        hadj[i].append(j)
                        hadj[j].append(i)

            target_valence = {"O": 2, "B": 3}
            for i in heavy_idx:
                sp = species[i]
                if sp not in target_valence:
                    continue
                if sp == "O" and self._oxygen_protonated(i, species, coords):
                    continue
                # Score bond order, not neighbour count. A ketone oxygen has a
                # single heavy neighbour and is already complete; counting
                # neighbours made it look one short and put an H on it, turning
                # every C=O in 1012 into a hydroxyl - 85 of the 138 mis-capped
                # sites across the outlier set came from this one line.
                cur_deg = self._local_valence_used(i, species, coords)
                deficit = max(0, target_valence[sp] - cur_deg)
                if deficit <= 0:
                    continue

                base = np.zeros(3)
                if hadj.get(i):
                    c0 = np.array(coords[i], dtype=float)
                    for nb in hadj[i]:
                        base -= (np.array(coords[nb], dtype=float) - c0)
                else:
                    base = np.array([1.0, 0.0, 0.0])

                for _ in range(deficit):
                    self._place_capping_h_relaxing(i, base, self.cap_bond_length(sp), species, coords, capped_h_flags=capped_h_flags)

        # Keep helper heavy atoms fixed; only adjust capped H atoms.
        self._drop_clipped_ring_stubs(species, coords, capped_h_flags)
        self._cap_severed_double_bond_sites(species, coords, capped_h_flags)
        self._cap_open_oxygens(species, coords, capped_h_flags)
        capped_h_indices = [i for i, is_cap in enumerate(capped_h_flags) if is_cap and species[i] == "H"]
        self.optimize_capped_h_geometry_only(species, coords, capped_h_indices)
        # Caps on neighbouring cut sites are placed independently and can be
        # aimed into the same pocket, so they are separated here - before any
        # second layer is built, so the layer is duplicated from a monomer that
        # is already clear of itself.
        self._relieve_cap_clashes(species, coords, capped_h_indices,
                                  capped_h_flags=capped_h_flags)
        _label = str(output_path or 'cof_fragment')

        # Global layered-COF rule for Path J: if a face-to-face layer spacing is
        # present and dimer output is requested, duplicate the completed fragment
        # by the nearest stacking vector from the crystal.
        layer_mode = getattr(self, "layer_mode", "auto")
        abc = np.array(struct.lattice.abc, dtype=float)
        stack_axis = int(np.argmin(abc))
        stack_len = float(abc[stack_axis])
        if layer_mode != "monomer" and len(species) > 0:
            partner = self._find_stacked_partner(
                struct, species, coords, label=" (Path J)",
                cap_flags=list(capped_h_flags))
            if partner is not None:
                self.partner_op = partner
                self.partner_vec = partner[1] if np.allclose(partner[0], np.eye(3)) else None
                base_species = list(species)
                base_coords = [np.array(c, dtype=float) for c in coords]
                base_flags = list(capped_h_flags)
                species = base_species + base_species
                coords = base_coords + self._apply_partner_op(partner, base_coords)
                capped_h_flags = base_flags + base_flags
                capped_h_indices = list(capped_h_indices) + [
                    i + len(base_species) for i in capped_h_indices
                ]
                self._relieve_cap_clashes(species, coords, capped_h_indices)

        # Parity is checked on the FINAL system, after any second layer has
        # been added. A monomer with an odd electron count doubles to an even
        # one, so running this before duplication makes the repair mutilate a
        # cap to solve a problem the emitted dimer does not have - that is what
        # stripped the hydrogen off 167's aldimine and left a nitrogen with a
        # single bond that RDKit cannot even assign a valence to.
        species, coords, capped_h_indices = self.fix_odd_electron_multiplicity(
            species, coords, capped_h_indices, label=_label
        )

        if output_path:
            mol = Molecule(species, coords)
            mol.to(filename=output_path, fmt="xyz")
            print("  -> COF Path J (coffragmentor node+linker combine).")
            print("  -> Helper fragments available in cof_nodes_lib/ and cof_linkers_lib/.")
            print(f"Final size: {len(species)} atoms")
            print(f"Saved: {output_path}")
        return FragmentResult(species=species, coords=coords,
                              capped_h=list(capped_h_indices))

    def extract(self, cif_path, output_path="cof_fragment.xyz", center_idx=-1, minimize=False, single_linker=False):
        """`single_linker` only applies together with `minimize`: keep the node
        plus exactly one complete linker instead of trimming the remaining
        linkers to their first ring. Used as a fallback for large-node COFs
        where first-ring trimming cannot shrink the fragment meaningfully.
        """
        self.extracted_linkers = []
        self.extracted_nodes = []
        print(f"Loading '{cif_path}'...")
        try:
            struct = Structure.from_file(cif_path, occupancy_tolerance=100.0)
            self._parent_struct = struct
            self._length_scale_value = None
        except Exception as exc:
            print(f"  Standard CIF load failed: {exc}")
            print("  Retrying with tolerant CIF parser...")
            parser = CifParser(cif_path, occupancy_tolerance=2.1)
            structs = parser.get_structures(primitive=False)
            if not structs:
                raise
            struct = structs[0]
        self.structure = struct
        combined = self._try_coffragmentor_node_linker_fragment(
            cif_path, output_path, minimize=minimize, single_linker=single_linker
        )
        if combined is not None:
            return combined
        if single_linker:
            # The node+one-linker fallback is only defined for the
            # coffragmentor node+linker route; without that decomposition
            # there is nothing to drop, so report no result rather than
            # silently returning a fragment identical to the standard one.
            return None
        combined = self._try_cof_graph_node_linker_fragment(cif_path, output_path, minimize=minimize)
        if combined is not None:
            return combined
        # Guests are dropped here only: this path builds its own graph and has
        # no raw-CIF index bookkeeping. Path J (coffragmentor) keeps the raw
        # structure because its block indices point into it.
        struct = self._strip_discrete_guests(struct)
        print("Creating supercell...")
        self._parent_struct = struct
        self._length_scale_value = None
        dims = [max(1, int(np.ceil(28.0 / a))) for a in struct.lattice.abc]
        dims = [max(3, d) if a < 15.0 else d for d, a in zip(dims, struct.lattice.abc)]
        supercell = struct * dims

        def _site_symbol(site):
            try:
                return site.specie.symbol
            except Exception:
                # Disordered site: choose highest-occupancy species.
                return max(site.species.items(), key=lambda kv: kv[1])[0].symbol

        sc_sym = [_site_symbol(site) for site in supercell]

        print("Building bond graph...")
        all_neigh = supercell.get_all_neighbors(r=2.4)
        graph = [[] for _ in range(len(supercell))]
        for i, neighs in enumerate(all_neigh):
            si = sc_sym[i]
            ci = supercell[i].coords
            for n in neighs:
                j = n.index
                if j <= i:
                    continue
                d = np.linalg.norm(ci - n.coords)
                if self.is_valid_bond(si, sc_sym[j], d):
                    graph[i].append(j)
                    graph[j].append(i)

        structure_stem = Path(cif_path).stem

        # Boroxine-like node+linker strict path (previously COF-6-specific):
        # detect building blocks by cutting B-O bridges, then assemble node +
        # attached linkers from topology similarity (not filename).
        if True:
            cut_edges = []
            for i in range(len(supercell)):
                si = sc_sym[i]
                for j in graph[i]:
                    if j <= i:
                        continue
                    sj = sc_sym[j]
                    if {si, sj} == {"B", "O"}:
                        cut_edges.append((i, j))

            if cut_edges:
                g2 = [set(nbs) for nbs in graph]
                for i, j in cut_edges:
                    if j in g2[i]:
                        g2[i].remove(j)
                    if i in g2[j]:
                        g2[j].remove(i)

                comp_id = [-1] * len(supercell)
                comps = []
                cid = 0
                for i in range(len(supercell)):
                    if comp_id[i] != -1:
                        continue
                    q = deque([i])
                    comp_id[i] = cid
                    comp = {i}
                    while q:
                        u = q.popleft()
                        for v in g2[u]:
                            if comp_id[v] == -1:
                                comp_id[v] = cid
                                comp.add(v)
                                q.append(v)
                    comps.append(comp)
                    cid += 1

                # classify components; swap node/linker assignment for COF-6
                # per project convention: node is B-containing unit.
                node_candidates = []
                for k, comp in enumerate(comps):
                    ccount = sum(1 for x in comp if sc_sym[x] == "C")
                    bcount = sum(1 for x in comp if sc_sym[x] == "B")
                    ocount = sum(1 for x in comp if sc_sym[x] == "O")
                    if bcount >= 1 and ccount >= 6:
                        node_candidates.append(k)

                if node_candidates:
                    ctr = supercell.lattice.get_cartesian_coords([0.5, 0.5, 0.5])

                    # Topology-similarity gate: require a boroxine-like node
                    # signature (B-rich aromatic node) before entering this
                    # strict node+linker path.
                    def _node_sig(comp):
                        ccount = sum(1 for x in comp if sc_sym[x] == "C")
                        bcount = sum(1 for x in comp if sc_sym[x] == "B")
                        ocount = sum(1 for x in comp if sc_sym[x] == "O")
                        return ccount, bcount, ocount
                    center_probe = min(node_candidates, key=lambda k: round(float(np.linalg.norm(np.mean([supercell[i].coords for i in comps[k]], axis=0) - ctr)), 3))
                    cc, bb, oo = _node_sig(comps[center_probe])
                    is_boroxine_like = (bb >= 2 and 4 <= cc <= 12 and oo <= 2)
                    if not is_boroxine_like:
                        pass
                    else:
                        def comp_center(k):
                            return np.mean([supercell[i].coords for i in comps[k]], axis=0)

                        # Build component adjacency from cut edges.
                        comp_graph = {k: set() for k in range(len(comps))}
                        for i, j in cut_edges:
                            ci, cj = comp_id[i], comp_id[j]
                            if ci != cj:
                                comp_graph[ci].add(cj)
                                comp_graph[cj].add(ci)

                        def flood_keep(node_set):
                            forbidden_nodes = set(node_candidates) - set(node_set)
                            keep = set(node_set)
                            qcg = deque(node_set)
                            while qcg:
                                ca = qcg.popleft()
                                for cb in comp_graph.get(ca, set()):
                                    if cb in keep or cb in forbidden_nodes:
                                        continue
                                    keep.add(cb)
                                    qcg.append(cb)
                            return keep

                        center_node = min(node_candidates, key=lambda k: round(float(np.linalg.norm(comp_center(k) - ctr)), 3))
                        # Build one chemically clean monomer first; for dimer mode
                        # we duplicate this validated monomer with a layer shift.
                        do_stack_dimer = (getattr(self, "layer_mode", "auto") != "monomer")
                        chosen_nodes = [center_node]

                        node_set = set(chosen_nodes)
                        if minimize:
                            # COF-6 minimum: keep center node + one O-rich linker
                            # component only (no extra terminal B-rich components).
                            neighbor_candidates = [k for k in comp_graph.get(center_node, set()) if k not in node_candidates]
                            if not neighbor_candidates:
                                neighbor_candidates = [k for k in comp_graph.get(center_node, set()) if k != center_node]

                            branch_start = None
                            if neighbor_candidates:
                                def lk_key(k):
                                    ccount = sum(1 for x in comps[k] if sc_sym[x] == "C")
                                    bcount = sum(1 for x in comps[k] if sc_sym[x] == "B")
                                    ocount = sum(1 for x in comps[k] if sc_sym[x] == "O")
                                    return (ocount, -bcount, ccount, len(comps[k]))
                                branch_start = max(neighbor_candidates, key=lk_key)

                            keep_comps = set(node_set)
                            if branch_start is not None:
                                keep_comps.add(branch_start)
                        else:
                            keep_comps = flood_keep(node_set)
                        keep_atoms = set()
                        for k in keep_comps:
                            keep_atoms |= comps[k]

                        # Build coordinates with unwrapping (existing routine below)
                        sc_center_idx = min(comps[center_node], key=lambda i: round(float(np.linalg.norm(supercell[i].coords - ctr)), 3))
                        unwrapped = [None] * len(supercell)
                        unwrapped[sc_center_idx] = np.array(supercell[sc_center_idx].coords)
                        q = deque([sc_center_idx])
                        while q:
                            i = q.popleft()
                            ui = unwrapped[i]
                            fi = np.array(supercell[i].frac_coords)
                            for j in graph[i]:
                                if unwrapped[j] is not None:
                                    continue
                                fj = np.array(supercell[j].frac_coords)
                                dfrac = fj - fi
                                dfrac -= np.round(dfrac)
                                unwrapped[j] = ui + supercell.lattice.get_cartesian_coords(dfrac)
                                q.append(j)
                        for i in range(len(unwrapped)):
                            if unwrapped[i] is None:
                                unwrapped[i] = np.array(supercell[i].coords)

                        # Align kept cut-components to nearest periodic images to
                        # avoid wrong wrapping / apparent dangling atoms in dimer.
                        lattice = np.array(supercell.lattice.matrix, dtype=float)
                        comp_shift = {k: np.zeros(3) for k in keep_comps}
                        node_root = center_node
                        comp_adj = {k: [] for k in keep_comps}
                        for i, j in cut_edges:
                            ci, cj = comp_id[i], comp_id[j]
                            if ci in keep_comps and cj in keep_comps and ci != cj:
                                comp_adj[ci].append((cj, i, j))
                                comp_adj[cj].append((ci, j, i))

                        qcomp = deque([node_root])
                        seen_comp = {node_root}
                        while qcomp:
                            ca = qcomp.popleft()
                            shift_a = comp_shift[ca]
                            for cb, ia, ib in comp_adj.get(ca, []):
                                if cb in seen_comp:
                                    continue
                                pa = np.array(unwrapped[ia], dtype=float) + shift_a
                                pb0 = np.array(unwrapped[ib], dtype=float)
                                best = None
                                bestd = float('inf')
                                for aa in (-1, 0, 1):
                                    for bb in (-1, 0, 1):
                                        for cc in (-1, 0, 1):
                                            sh = aa * lattice[0] + bb * lattice[1] + cc * lattice[2]
                                            d = float(np.linalg.norm(pa - (pb0 + sh)))
                                            if d < bestd:
                                                bestd = d
                                                best = sh
                                comp_shift[cb] = best
                                seen_comp.add(cb)
                                qcomp.append(cb)

                        # Apply component shifts to kept atoms.
                        for k in keep_comps:
                            sh = comp_shift.get(k)
                            if sh is None:
                                continue
                            for gi in comps[k]:
                                if gi in keep_atoms:
                                    unwrapped[gi] = np.array(unwrapped[gi], dtype=float) + sh

                        self._export_cof6_fallback_library(structure_stem, comps, comp_id, center_node, comp_graph, unwrapped, sc_sym)

                        ordered = sorted(keep_atoms)
                        local = {gi: li for li, gi in enumerate(ordered)}
                        species = [sc_sym[i] for i in ordered]
                        coords = [np.array(unwrapped[i]) for i in ordered]
                        capped_h_flags = [False] * len(species)

                        # cap edges cut to excluded components
                        for u in ordered:
                            li = local[u]
                            su = species[li]
                            if su == "H":
                                continue
                            for v in graph[u]:
                                if v in keep_atoms:
                                    continue
                                vec = np.array(unwrapped[v]) - np.array(unwrapped[u])
                                self.place_capping_h(li, vec, self.cap_bond_length(su), species, coords, min_hh=1.5, capped_h_flags=capped_h_flags)

                        capped_h_indices = [i for i, f in enumerate(capped_h_flags) if f and species[i] == "H"]
                        self.optimize_capped_h_geometry_only(species, coords, capped_h_indices)
                        _label = str(output_path or 'cof_fragment')
                        species, coords, capped_h_indices = self.fix_odd_electron_multiplicity(species, coords, capped_h_indices, label=_label)

                        if do_stack_dimer:
                            # Use geometric layer shift from nearest node component
                            # (minimum-image), not shortest lattice vector.
                            stack_vec = None
                            others = [k for k in node_candidates if k != center_node]
                            if others:
                                c0 = np.mean([supercell[i].coords for i in comps[center_node]], axis=0)
                                fi0 = np.mean([supercell[i].frac_coords for i in comps[center_node]], axis=0)
                                best_d = float('inf')
                                best_v = None
                                for k in others:
                                    ck = np.mean([supercell[i].coords for i in comps[k]], axis=0)
                                    fik = np.mean([supercell[i].frac_coords for i in comps[k]], axis=0)
                                    dfrac = np.array(fik) - np.array(fi0)
                                    dfrac -= np.round(dfrac)
                                    v = np.array(supercell.lattice.get_cartesian_coords(dfrac), dtype=float)
                                    d = float(np.linalg.norm(v))
                                    if d < best_d and d > 1e-6:
                                        best_d = d
                                        best_v = v
                                # Expected interlayer spacing for COF-6 is around 3.6 A.
                                if best_v is not None and 2.0 <= best_d <= 6.0:
                                    stack_vec = best_v

                            if stack_vec is None:
                                lat = np.array(supercell.lattice.matrix, dtype=float)
                                stack_vec = min(lat, key=lambda v: round(float(np.linalg.norm(v)), 3))

                            self.partner_vec = stack_vec
                            base_species = list(species)
                            base_coords = [np.array(c, dtype=float) for c in coords]
                            species = base_species + base_species
                            coords = base_coords + [c + stack_vec for c in base_coords]

                        print("  -> COF Path J6 (boroxine-like node+all attached linkers).")
                        print(f"Final size: {len(species)} atoms")
                        mol = Molecule(species, coords)
                        if output_path:
                            mol.to(filename=output_path, fmt="xyz")
                            print(f"Saved: {output_path}")
                        return FragmentResult(species=species, coords=coords,
                                              capped_h=list(capped_h_indices))

        bo_node_species = {"B", "O"}
        bo_node_atoms = {i for i in range(len(supercell)) if sc_sym[i] in bo_node_species}

        ctr = supercell.lattice.get_cartesian_coords([0.5, 0.5, 0.5])

        path_mode = "A"
        node_atoms = set()
        core_nodes = set()
        node_species = set()

        # Path H (COF-105-like only): large-cell Si-node SBU
        # SBU = Si + 4 phenyl; linker branch is B-ended 3-edge side.
        si_nodes = [i for i, el in enumerate(sc_sym) if el == "Si"]
        if si_nodes and max(struct.lattice.abc) > 40.0:
            h_cores = []
            for si in si_nodes:
                core = {si}
                qh = deque([(si, 0)])
                seen_h = {si}
                while qh:
                    u, dep = qh.popleft()
                    if dep >= 5:
                        continue
                    for v in graph[u]:
                        if v in seen_h or sc_sym[v] == "H":
                            continue
                        sv = sc_sym[v]
                        if sv in {"B", "O"}:
                            continue
                        if sv not in {"Si", "C"}:
                            continue
                        seen_h.add(v)
                        core.add(v)
                        qh.append((v, dep + 1))
                ccount = sum(1 for i in core if sc_sym[i] == "C")
                if ccount >= 12:
                    h_cores.append(core)

            if h_cores:
                def _ctr(core):
                    return np.mean([supercell[i].coords for i in core], axis=0)
                center_core = min(h_cores, key=lambda c: round(float(np.linalg.norm(_ctr(c) - ctr)), 3))
                core_nodes = set(center_core)
                node_atoms = set().union(*h_cores)
                node_species = {"Si"}
                if center_idx >= 0:
                    sc_center_idx = center_idx
                else:
                    si_in_core = [i for i in center_core if sc_sym[i] == "Si"]
                    pool = si_in_core if si_in_core else list(center_core)
                    sc_center_idx = min(pool, key=lambda i: round(float(np.linalg.norm(supercell[i].coords - ctr)), 3))
                path_mode = "H"
                print(f"  -> COF Path H (COF-105 Si-node SBU). cores: {len(h_cores)}, core size: {len(center_core)}")

        if path_mode == "A" and bo_node_atoms:
            node_species = bo_node_species
            node_atoms = set(bo_node_atoms)

            if center_idx >= 0:
                sc_center_idx = center_idx
            else:
                sc_center_idx = min(node_atoms, key=lambda i: round(float(np.linalg.norm(supercell[i].coords - ctr)), 3))

            node_comps = []
            seen = set()
            for seed in node_atoms:
                if seed in seen:
                    continue
                comp = {seed}
                q = deque([seed])
                seen.add(seed)
                while q:
                    u = q.popleft()
                    for v in graph[u]:
                        if v in node_atoms and v not in seen:
                            seen.add(v)
                            comp.add(v)
                            q.append(v)
                node_comps.append(comp)

            center_comp = None
            for comp in node_comps:
                if sc_center_idx in comp:
                    center_comp = comp
                    break
            if center_comp is None:
                center_comp = {sc_center_idx}

            core_nodes = set(center_comp)
            center_sig = {}
            for i in center_comp:
                el = sc_sym[i]
                center_sig[el] = center_sig.get(el, 0) + 1

            # Path I (COF-108-like only): tetra-C-centered aryl node in B/O frameworks.
            if "Si" not in sc_sym and center_sig.get("B", 0) == 1 and center_sig.get("O", 0) == 2 and len(center_comp) == 3:
                c_nodes = []
                for ci in range(len(supercell)):
                    if sc_sym[ci] != "C":
                        continue
                    c_nbs = [j for j in graph[ci] if sc_sym[j] == "C"]
                    h_nbs = [j for j in graph[ci] if sc_sym[j] == "H"]
                    if len(c_nbs) == 4 and len(h_nbs) == 0:
                        c_nodes.append(ci)

                i_cores = []
                for c0 in c_nodes:
                    core = {c0}
                    qh = deque([(c0, 0)])
                    seen_h = {c0}
                    while qh:
                        u, dep = qh.popleft()
                        if dep >= 5:
                            continue
                        for v in graph[u]:
                            if v in seen_h or sc_sym[v] == "H":
                                continue
                            sv = sc_sym[v]
                            if sv in {"B", "O"}:
                                continue
                            if sv != "C":
                                continue
                            seen_h.add(v)
                            core.add(v)
                            qh.append((v, dep + 1))
                    ccount = sum(1 for ii in core if sc_sym[ii] == "C")
                    if ccount >= 12:
                        i_cores.append(core)

                if i_cores:
                    def _ctr(core):
                        return np.mean([supercell[ii].coords for ii in core], axis=0)
                    center_core = min(i_cores, key=lambda c: round(float(np.linalg.norm(_ctr(c) - ctr)), 3))
                    core_nodes = set(center_core)
                    node_atoms = set().union(*i_cores)
                    node_species = {"C"}
                    if center_idx >= 0:
                        sc_center_idx = center_idx
                    else:
                        c_in_core = [ii for ii in center_core if sc_sym[ii] == "C"]
                        pool = c_in_core if c_in_core else list(center_core)
                        sc_center_idx = min(pool, key=lambda ii: round(float(np.linalg.norm(supercell[ii].coords - ctr)), 3))
                    path_mode = "I"
                    print(f"  -> COF Path I (COF-108 tetra-C node SBU). cores: {len(i_cores)}, core size: {len(center_core)}")

            layered_candidates = []
            single_block_layer_vec = None
            center_list = list(center_comp)
            for comp in node_comps:
                if comp is center_comp:
                    continue
                sig = {}
                for i in comp:
                    el = sc_sym[i]
                    sig[el] = sig.get(el, 0) + 1
                if sig != center_sig:
                    continue

                min_d = float("inf")
                min_pair = None
                for i in center_list:
                    ci = supercell[i].coords
                    for j in comp:
                        d = np.linalg.norm(ci - supercell[j].coords)
                        if d < min_d:
                            min_d = d
                            min_pair = (i, j)
                layered_candidates.append((min_d, comp, min_pair))

            layered_component_count = 1
            if path_mode == "A" and layered_candidates:
                layered_candidates.sort(key=lambda x: round(x[0], 3))
                best_d, best_comp, best_pair = layered_candidates[0]
                if 1.0 <= best_d <= 4.5:
                    if best_pair is not None:
                        single_block_layer_vec = np.array(supercell[best_pair[1]].coords) - np.array(supercell[best_pair[0]].coords)
                    layer_mode = getattr(self, "layer_mode", "auto")
                    is_single_block_topology = len(center_comp) <= 2
                    if layer_mode == "monomer" or is_single_block_topology:
                        # Keep single-layer node set. Single-building-block COFs
                        # build dimers later by duplicating the finished fragment
                        # with the closest-layer vector.
                        pass
                    else:
                        # Keep exactly one adjacent layer (dimer-like), not all
                        # symmetry-tied neighbors, to avoid unintended 3-layer
                        # normal fragments in structures like COF-6.
                        core_nodes |= set(best_comp)
                        layered_component_count = 2
                        path_mode = "B"

            if path_mode == "B":
                print(f"  -> COF Path B (Layered set). Node components: {layered_component_count}, spacing: {best_d:.2f} A")
            elif path_mode == "A":
                print(f"  -> COF Path A (Single node). Node component size: {len(center_comp)}")

        elif path_mode == "A":
            # Path C for COF-3xx-like families: use tetra-connected central
            # carbon nodes (carbon bonded to 4 heavy neighbors, mostly carbons).
            c4_nodes = []
            for i in range(len(supercell)):
                if sc_sym[i] != "C":
                    continue
                heavy_nbs = [v for v in graph[i] if sc_sym[v] != "H"]
                if len(heavy_nbs) < 4:
                    continue
                c_nbs = sum(1 for v in heavy_nbs if sc_sym[v] == "C")
                if len(heavy_nbs) >= 4 and c_nbs >= 3:
                    c4_nodes.append(i)

            if c4_nodes:
                node_atoms = set(c4_nodes)
                if center_idx >= 0:
                    sc_center_idx = center_idx
                else:
                    sc_center_idx = min(c4_nodes, key=lambda i: round(float(np.linalg.norm(supercell[i].coords - ctr)), 3))
                core_nodes = {sc_center_idx}
                path_mode = "C"
                print(f"  -> COF Path C (Tetra-C node). Node candidates: {len(c4_nodes)}")
            else:
                # Path D for porphyrinic COFs (e.g., COF-366): detect the N4 core.
                #
                # A porphyrin core is a specific object - four nitrogens about
                # 2.05 A from a common centre, roughly coplanar, the pocket
                # that would hold a metal. The rule here used to be "four or
                # more nitrogens within six BONDS of each other", which is a
                # statement about graph proximity that any nitrogen-rich sheet
                # satisfies: across this collection it called 317 structures
                # porphyrinic where only 31 have an N4 core at all. 187's
                # triazine framework matched it, and because the whole sheet
                # came back as one core the structure was emitted as a single
                # 466-atom blob. Geometry is what distinguishes a porphyrin,
                # so geometry is what is tested.
                heavy_ok = lambda x: sc_sym[x] != "H"
                n_atoms = [i for i in range(len(supercell)) if sc_sym[i] == "N"]
                porph_cores = []
                if len(n_atoms) >= 4:
                    _lat = supercell.lattice
                    _frac = {i: np.asarray(supercell[i].frac_coords, dtype=float)
                             for i in n_atoms}

                    def _mi(i, j):
                        """i -> j as a cartesian vector, nearest periodic image.

                        Raw supercell coordinates are not enough: a porphyrin
                        that straddles a cell edge has its nitrogens in
                        different images and they measure 30 A apart, which is
                        why 28 and 807 - both genuinely porphyrinic - found no
                        core until this was minimum-image.
                        """
                        df = _frac[j] - _frac[i]
                        df -= np.round(df)
                        return _lat.get_cartesian_coords(df)

                    # Which molecule each atom belongs to. Geometry alone is not
                    # enough: two nitrogens in one layer and the two stacked
                    # 3.5 A above them form a flat rectangle whose corners are
                    # all 2.1 A from its centre, so 187 produced 432 "cores"
                    # spanning its layers. A porphyrin's four nitrogens sit in
                    # ONE macrocycle, hence one bonded component.
                    comp_of = {}
                    _next_cid = 0
                    for _seed in range(len(supercell)):
                        if _seed in comp_of or not heavy_ok(_seed):
                            continue
                        comp_of[_seed] = _next_cid
                        _stack = [_seed]
                        while _stack:
                            _u = _stack.pop()
                            for _v in graph[_u]:
                                if _v not in comp_of and heavy_ok(_v):
                                    comp_of[_v] = _next_cid
                                    _stack.append(_v)
                        _next_cid += 1

                    # A porphyrin's nitrogens are 2.9 A apart across the pocket
                    # and 4.2 A on the diagonal, so 4.6 A bounds the whole core.
                    near = {}
                    for i in n_atoms:
                        near[i] = [j for j in n_atoms
                                   if j != i
                                   and float(np.linalg.norm(_mi(i, j))) < 4.6]
                    seen_quads = set()
                    for i in n_atoms:
                        pool = [j for j in near[i] if j > i]
                        if len(pool) > 24:
                            pool = sorted(pool,
                                          key=lambda j: (round(float(np.linalg.norm(_mi(i, j))), 3), j))[:24]
                        for trio in itertools.combinations(sorted(pool), 3):
                            quad = (i,) + trio
                            key = tuple(sorted(quad))
                            if key in seen_quads:
                                continue
                            if len({comp_of.get(k) for k in quad}) != 1:
                                continue
                            pts = np.array([np.zeros(3)] + [_mi(i, k) for k in trio])
                            if any(float(np.linalg.norm(pts[a] - pts[b])) >= 4.6
                                   for a, b in itertools.combinations(range(4), 2)):
                                continue
                            ctr = pts.mean(axis=0)
                            radii = np.linalg.norm(pts - ctr, axis=1)
                            if radii.min() < 1.85 or radii.max() > 2.35:
                                continue
                            # The smallest singular value is the out-of-plane
                            # spread; a porphyrin's N4 pocket is flat.
                            sv = np.linalg.svd(pts - ctr, compute_uv=False)
                            if sv[2] > 0.12 * max(float(sv[0]), 1e-9):
                                continue
                            # Inside that molecule they must also be close along
                            # the bonds: a porphyrin's opposite nitrogens are 8
                            # bonds apart through the macrocycle, and nothing
                            # further away belongs to one core.
                            _reach = {quad[0]}
                            _q = deque([(quad[0], 0)])
                            while _q:
                                _u, _d = _q.popleft()
                                if _d >= 8:
                                    continue
                                for _v in graph[_u]:
                                    if _v in _reach or not heavy_ok(_v):
                                        continue
                                    _reach.add(_v)
                                    _q.append((_v, _d + 1))
                            if not set(quad) <= _reach:
                                continue
                            seen_quads.add(key)
                            # core atoms: the N4 plus everything within 2 bonds
                            core = set(quad)
                            _q = deque([(u, 0) for u in quad])
                            _seen = set(quad)
                            while _q:
                                _u, _d = _q.popleft()
                                if _d >= 2:
                                    continue
                                for _v in graph[_u]:
                                    if _v in _seen or not heavy_ok(_v):
                                        continue
                                    _seen.add(_v)
                                    core.add(_v)
                                    _q.append((_v, _d + 1))
                            porph_cores.append(core)

                if porph_cores:
                    # pick core nearest supercell center
                    def core_ctr(core):
                        return np.mean([supercell[i].coords for i in core], axis=0)
                    core_nodes = min(porph_cores, key=lambda c: round(float(np.linalg.norm(core_ctr(c) - ctr)), 3))
                    node_atoms = set().union(*porph_cores)
                    if center_idx >= 0:
                        sc_center_idx = center_idx
                    else:
                        sc_center_idx = min(core_nodes, key=lambda i: round(float(np.linalg.norm(supercell[i].coords - ctr)), 3))
                    path_mode = "D"
                    print(f"  -> COF Path D (Porphyrin core). N-rich cores: {len(porph_cores)}")
                else:
                    node_atoms = set()
                    # Centre on a metal when there is one: in a metallo-COF
                    # whose metal is its node (93's Co(terpyridine)2, bound by
                    # coordination rather than any COF linkage) the nearest
                    # heavy atom is an arbitrary ring carbon and the sphere
                    # missed the Co entirely.
                    _metal_sites = [i for i in range(len(supercell)) if sc_sym[i] in self.METALS]
                    metal_center_mode = bool(_metal_sites) and center_idx < 0
                    if center_idx >= 0:
                        sc_center_idx = center_idx
                    else:
                        sc_center_idx = min(
                            _metal_sites or (i for i in range(len(supercell)) if sc_sym[i] != "H"),
                            key=lambda i: (round(float(np.linalg.norm(supercell[i].coords - ctr)), 3), i),
                        )
                    core_nodes = {sc_center_idx}
                    print("  -> COF Path A (Fallback single-center mode"
                          + (f", centred on {sc_sym[sc_center_idx]}" if _metal_sites else "") + ").")
                    print("Warning: Rare fallback COF topology detected (e.g., COF-505-like helix).")
                    print("  -> This topology is not implemented yet in UniFrag.")
        unwrapped = [None] * len(supercell)
        unwrapped[sc_center_idx] = np.array(supercell[sc_center_idx].coords)
        q = deque([sc_center_idx])
        while q:
            i = q.popleft()
            ui = unwrapped[i]
            fi = np.array(supercell[i].frac_coords)
            for j in graph[i]:
                if unwrapped[j] is not None:
                    continue
                fj = np.array(supercell[j].frac_coords)
                dfrac = fj - fi
                dfrac -= np.round(dfrac)
                unwrapped[j] = ui + supercell.lattice.get_cartesian_coords(dfrac)
                q.append(j)
        for i in range(len(unwrapped)):
            if unwrapped[i] is None:
                unwrapped[i] = np.array(supercell[i].coords)

        cpos = np.array(unwrapped[sc_center_idx])
        sphere = {i for i in range(len(supercell)) if np.linalg.norm(np.array(unwrapped[i]) - cpos) <= self.radius}

        # Normal B/O-COF rule: build as node + all fully attached linker
        # components around the kept node set.
        if (not minimize) and (path_mode in {"A", "B"}) and node_atoms:
            final = set(core_nodes)
            broken = []

            non_node = [i for i in range(len(supercell)) if i not in node_atoms]
            non_node_set = set(non_node)
            seen_non = set()
            comps = []
            for seed in non_node:
                if seed in seen_non:
                    continue
                qn = deque([seed])
                seen_non.add(seed)
                comp = {seed}
                while qn:
                    u = qn.popleft()
                    for v in graph[u]:
                        if v in non_node_set and v not in seen_non:
                            seen_non.add(v)
                            comp.add(v)
                            qn.append(v)
                comps.append(comp)

            for comp in comps:
                touches_core = False
                for u in comp:
                    for v in graph[u]:
                        if v in core_nodes:
                            touches_core = True
                            break
                    if touches_core:
                        break
                if touches_core:
                    final |= comp

            # NOTE: do NOT export node/linker building blocks from this block.
            # `core_nodes` here is only the B/O node-species seed (it can even
            # collapse to a single atom), and `comps` are unbounded BFS
            # components over every non-node atom in the supercell, so a
            # "linker" can come out as the whole framework or as a stray
            # single H. For single-block Path A topologies this `final` set is
            # also discarded outright further below and rebuilt by the
            # `single_block_keep_heavy` branch, so anything exported here
            # would not even correspond to the fragment that is written out.

            # Boundary cuts for capping: any kept atom bonded to excluded atom.
            for u in list(final):
                for v in graph[u]:
                    if v in final:
                        continue
                    broken.append((u, np.array(unwrapped[v]) - np.array(unwrapped[u])))
        else:
            # Grow from core B/O nodes only; this avoids detached islands from
            # direct sphere-seeding while still keeping local linker chemistry.
            final = set(core_nodes)
            visited = set(core_nodes)
            queue = deque(core_nodes)
            broken = []
            while queue:
                u = queue.popleft()
                su = sc_sym[u]
                if u in node_atoms and u not in core_nodes:
                    continue
                for v in graph[u]:
                    if v in node_atoms and v not in core_nodes:
                        broken.append((u, np.array(unwrapped[v]) - np.array(unwrapped[u])))
                        continue
                    if v in visited:
                        continue
                    visited.add(v)
                    final.add(v)
                    queue.append(v)

        single_block_keep_heavy = None
        dimer_already_built = False

        # Helper export for single-building-block Path-A COFs (e.g., COF-JLU2):
        # keep one ring-centered motif with C/N arms and two O groups.
        try:
            if path_mode == "A" and len(core_nodes) <= 2:
                center_cart = np.array(unwrapped[sc_center_idx], dtype=float)
                node_set = set(node_atoms)
                non_node = [i for i in final if i not in node_set and sc_sym[i] != "H"]
                # Single-block COFs may classify nearly all atoms as node; in that
                # case, fall back to all heavy atoms in final for motif extraction.
                if not non_node:
                    non_node = [i for i in final if sc_sym[i] != "H"]
                non_node_set = set(non_node)

                # pick nearest non-node component touching core
                seen_nn = set()
                best_comp = set()
                best_key = None
                for seed in non_node:
                    if seed in seen_nn:
                        continue
                    qn = deque([seed])
                    seen_nn.add(seed)
                    comp = {seed}
                    touches = False
                    while qn:
                        u = qn.popleft()
                        for v in graph[u]:
                            if v in core_nodes:
                                touches = True
                            if v in non_node_set and v not in seen_nn:
                                seen_nn.add(v)
                                comp.add(v)
                                qn.append(v)
                    if not touches:
                        continue
                    c_count = sum(1 for i in comp if sc_sym[i] == "C")
                    if c_count < 6:
                        continue
                    cctr = np.mean([np.array(unwrapped[i], dtype=float) for i in comp], axis=0)
                    key = (-c_count, float(np.linalg.norm(cctr - center_cart)), -len(comp))
                    if best_key is None or key < best_key:
                        best_key = key
                        best_comp = comp

                if best_comp:
                    carb = [i for i in best_comp if sc_sym[i] == "C"]
                    carb.sort(key=lambda i: round(float(np.linalg.norm(np.array(unwrapped[i], dtype=float) - center_cart)), 3))
                    ring = set(carb[:6])

                    # extend ring to connected carbons if needed
                    qext = deque(list(ring))
                    while qext and len(ring) < 6:
                        u = qext.popleft()
                        for v in graph[u]:
                            if v in best_comp and sc_sym[v] == "C" and v not in ring:
                                ring.add(v)
                                qext.append(v)
                                if len(ring) >= 6:
                                    break

                    # Keep a local motif around the aromatic ring seeds by graph
                    # distance. This preserves nearby functional groups (N/O arms)
                    # without extending into the full periodic chain.
                    keep_heavy = set(ring)
                    qloc = deque([(i, 0) for i in ring])
                    seen_loc = set(ring)
                    max_hops = 2
                    allowed = {"C", "N", "O", "B", "Si", "P", "S", "F", "Cl", "Br", "I"}
                    while qloc:
                        u, depth = qloc.popleft()
                        if depth >= max_hops:
                            continue
                        for v in graph[u]:
                            if v in seen_loc or v not in best_comp:
                                continue
                            sv = sc_sym[v]
                            if sv not in allowed:
                                continue
                            seen_loc.add(v)
                            keep_heavy.add(v)
                            qloc.append((v, depth + 1))

                    # Ensure terminal hetero atoms on this local block are kept
                    # even when component partitioning classifies them as node-side.
                    extra_hetero = set()
                    for u in list(keep_heavy):
                        if sc_sym[u] != "C":
                            continue
                        for v in graph[u]:
                            if sc_sym[v] in {"N", "O", "B"}:
                                extra_hetero.add(v)
                    keep_heavy |= extra_hetero

                    # Prune duplicated N-N terminal pairs on side arms: keep the N
                    # connected to the carbon framework, drop the distal extra N.
                    drop_n = set()
                    for nidx in list(keep_heavy):
                        if sc_sym[nidx] != "N":
                            continue
                        nn_in_keep = [nb for nb in graph[nidx] if nb in keep_heavy and sc_sym[nb] == "N"]
                        if not nn_in_keep:
                            continue
                        has_c_anchor = any(nb in keep_heavy and sc_sym[nb] == "C" for nb in graph[nidx])
                        if not has_c_anchor:
                            drop_n.add(nidx)
                    keep_heavy -= drop_n
                    if keep_heavy:
                        single_block_keep_heavy = set(keep_heavy)

                    keep = set(keep_heavy)
                    # hydrogens bonded to retained heavy atoms
                    for i in range(len(supercell)):
                        if sc_sym[i] != "H":
                            continue
                        for nb in graph[i]:
                            if nb in keep_heavy:
                                keep.add(i)
                                break

                    blk = sorted(keep)
                    if blk:
                        blk_sp = [sc_sym[i] for i in blk]
                        blk_co = [np.array(unwrapped[i], dtype=float) for i in blk]
                        self._export_cof_component_library(blk_sp, blk_co, structure_stem, "node")
        except Exception:
            pass

        # Metal-centred fallback: the metal is the node, so keep it with every
        # donor atom and the smallest ring through each donor (93: the whole
        # Co(terpyridine)2 unit). The ring motif above allows no metal and
        # would drop it. Bonds leaving this set are capped as usual below.
        if locals().get("metal_center_mode", False):
            single_block_keep_heavy = None
            m = sc_center_idx
            heavy_org = lambda x: sc_sym[x] != "H" and sc_sym[x] not in self.METALS

            def _smallest_ring_through(d, max_size=8):
                best = set()
                nbs = [x for x in graph[d] if heavy_org(x)]
                for a, b in itertools.combinations(nbs, 2):
                    prev, q = {a: None}, deque([a])
                    while q and b not in prev:
                        u = q.popleft()
                        for w in graph[u]:
                            if w not in prev and w != d and heavy_org(w):
                                prev[w] = u
                                q.append(w)
                    if b not in prev:
                        continue
                    path, u = [], b
                    while u is not None:
                        path.append(u)
                        u = prev[u]
                    if len(path) + 1 <= max_size and (not best or len(path) + 1 < len(best)):
                        best = set(path) | {d}
                return best

            final = {m}
            for d in graph[m]:
                if heavy_org(d):
                    final.add(d)
                    ring = _smallest_ring_through(d)
                    # No small ring (93's outer pyridines are open in the CIF):
                    # keep the donor's own neighbours so it is not a stub.
                    final |= ring or {x for x in graph[d] if heavy_org(x)}
            final |= {h for u in list(final) for h in graph[u] if sc_sym[h] == "H"}
            broken = []
            for u in list(final):
                for v in graph[u]:
                    if v in final or sc_sym[v] == "H":
                        continue
                    broken.append((u, np.array(unwrapped[v]) - np.array(unwrapped[u])))
            print(f"  -> COF metal-centred node: {sc_sym[m]} + {sum(1 for d in graph[m] if heavy_org(d))} "
                  f"donor atoms and their rings ({sum(1 for i in final if sc_sym[i] != 'H')} heavy atoms).")

        # For single-building-block COFs, construct the actual fragment directly
        # from extracted block(s), then proceed with standard edge capping.
        if single_block_keep_heavy:
            final = set(single_block_keep_heavy)

            def _extract_neighbor_single_block(v0, base_final):
                # Extract a full neighboring block from an attachment seed,
                # mirroring the center ring + functional-group rule.
                outside_heavy = {i for i in range(len(supercell)) if sc_sym[i] != "H" and i not in base_final}
                comp2 = set()
                qn2 = deque([v0])
                seen2 = {v0}
                while qn2:
                    u = qn2.popleft()
                    if u not in outside_heavy:
                        continue
                    comp2.add(u)
                    for w in graph[u]:
                        if w in seen2:
                            continue
                        if w in outside_heavy:
                            seen2.add(w)
                            qn2.append(w)

                if not comp2:
                    return set()

                v0_pos = np.array(unwrapped[v0], dtype=float)
                carb2 = [i for i in comp2 if sc_sym[i] == "C"]
                carb2.sort(key=lambda i: round(float(np.linalg.norm(np.array(unwrapped[i], dtype=float) - v0_pos)), 3))
                ring2 = set(carb2[:6])

                qext2 = deque(list(ring2))
                while qext2 and len(ring2) < 6:
                    u = qext2.popleft()
                    for w in graph[u]:
                        if w in comp2 and sc_sym[w] == "C" and w not in ring2:
                            ring2.add(w)
                            qext2.append(w)
                            if len(ring2) >= 6:
                                break

                keep2 = set(ring2)
                qloc2 = deque([(i, 0) for i in ring2])
                seen_loc2 = set(ring2)
                allowed2 = {"C", "N", "O", "B", "Si", "P", "S", "F", "Cl", "Br", "I"}
                max_hops2 = 2
                while qloc2:
                    u, depth = qloc2.popleft()
                    if depth >= max_hops2:
                        continue
                    for w in graph[u]:
                        if w in seen_loc2 or w not in comp2:
                            continue
                        sw = sc_sym[w]
                        if sw not in allowed2:
                            continue
                        seen_loc2.add(w)
                        keep2.add(w)
                        qloc2.append((w, depth + 1))

                extra2 = set()
                for u in list(keep2):
                    if sc_sym[u] != "C":
                        continue
                    for w in graph[u]:
                        if sc_sym[w] in {"N", "O", "B"} and w in comp2:
                            extra2.add(w)
                keep2 |= extra2

                drop_n2 = set()
                for nidx in list(keep2):
                    if sc_sym[nidx] != "N":
                        continue
                    nn_in = [nb for nb in graph[nidx] if nb in keep2 and sc_sym[nb] == "N"]
                    if not nn_in:
                        continue
                    has_c_anchor = any(nb in keep2 and sc_sym[nb] == "C" for nb in graph[nidx])
                    if not has_c_anchor:
                        drop_n2.add(nidx)
                keep2 -= drop_n2
                return keep2

            # Min: center + 1 attached block. Normal: center + 3 attached blocks.
            boundary_pairs = []
            center_final = set(final)
            for u in center_final:
                for v in graph[u]:
                    if sc_sym[v] == "H" or v in center_final:
                        continue
                    boundary_pairs.append((u, v))

            if boundary_pairs:
                center_cart = np.array(unwrapped[sc_center_idx], dtype=float)
                nn_pairs = [(u, v) for (u, v) in boundary_pairs if sc_sym[u] == "N" and sc_sym[v] == "N"]
                cand_pairs = nn_pairs if nn_pairs else boundary_pairs
                cand_pairs = sorted(
                    cand_pairs,
                    key=lambda uv: round(float(np.linalg.norm(np.array(unwrapped[uv[1]], dtype=float) - center_cart)), 3),
                )
                target_count = 1 if minimize else 3
                selected_pairs = []
                used_center_atoms = set()
                used_neighbor_atoms = set()
                for u, v in cand_pairs:
                    if u in used_center_atoms or v in used_neighbor_atoms:
                        continue
                    selected_pairs.append((u, v))
                    used_center_atoms.add(u)
                    used_neighbor_atoms.add(v)
                    if len(selected_pairs) >= target_count:
                        break

                for _, v0 in selected_pairs:
                    final |= _extract_neighbor_single_block(v0, center_final)

            broken = []
            for u in list(final):
                for v in graph[u]:
                    if sc_sym[v] == "H":
                        continue
                    if v in final:
                        continue
                    broken.append((u, np.array(unwrapped[v]) - np.array(unwrapped[u])))

        ordered = sorted(final)
        local = {gi: li for li, gi in enumerate(ordered)}
        species = [sc_sym[i] for i in ordered]
        coords = [np.array(unwrapped[i]) for i in ordered]
        capped_h_flags = [False] * len(species)

        broken_by_parent = {}
        for gi, vec in broken:
            broken_by_parent.setdefault(gi, []).append(vec)

        # Build kept-neighbor map in final fragment to improve capping direction
        # at linker termini (place H away from preserved bonded atoms).
        final_set = set(final)
        kept_neighbor_vectors = {}
        for gi in broken_by_parent:
            neigh_vecs = []
            gpos = np.array(unwrapped[gi])
            for nb in graph[gi]:
                if nb in final_set:
                    neigh_vecs.append(np.array(unwrapped[nb]) - gpos)
            kept_neighbor_vectors[gi] = neigh_vecs

        for gi, vecs in broken_by_parent.items():
            li = local.get(gi)
            if li is None:
                continue
            if species[li] == "H":
                continue
            if species[li] == "O" and self._oxygen_protonated(li, species, coords):
                continue

            # Primary direction: opposite of vectors to kept neighbors.
            dir_vec = np.zeros(3)
            kv = kept_neighbor_vectors.get(gi, [])
            if kv:
                for v in kv:
                    dir_vec -= v
            else:
                # Fallback: old behavior from removed-side average.
                for v in vecs:
                    dir_vec += v

            # Cap only true cut sites. Number of H is computed from local
            # valence deficit after cut, and limited by number of broken bonds.
            target_valence = {"C": 4, "B": 3, "Si": 4, "N": 3, "O": 2}
            sp = species[li]
            n_broken = len(vecs)
            if sp in target_valence and n_broken > 0:
                # Local valence already used in the current fragment (after the
                # cut), counting bond order: a nitrile N (C#N) is already
                # saturated by its single triple bond and must get no H at all,
                # and an imine N (C=N) needs one H rather than two.
                cur_deg = self._local_valence_used(li, species, coords)
                deficit = max(0, target_valence[sp] - cur_deg)
                n_cap = min(n_broken, deficit)

                # oxygen special-case: avoid protonating already protonated O
                if sp == "O" and self._oxygen_protonated(li, species, coords):
                    n_cap = 0

                for _ in range(n_cap):
                    self._place_capping_h_relaxing(li, dir_vec, self.cap_bond_length(sp), species, coords, capped_h_flags=capped_h_flags)

        # COF fragments can leave terminal O atoms without a broken heavy-atom
        # edge marker; cap those O sites with H before geometry refinement.
        kept_orig = self._drop_clipped_ring_stubs(species, coords, capped_h_flags)
        if kept_orig is not None:
            # The minimize trim below finds the core through `local`; stale
            # indices after a drop made it trim straight through 823's ZnPc
            # macrocycle.
            new_pos = {old: new for new, old in enumerate(kept_orig)}
            local = {gi: new_pos[li] for gi, li in local.items() if li in new_pos}
        self._cap_severed_double_bond_sites(species, coords, capped_h_flags)
        self._cap_open_oxygens(species, coords, capped_h_flags)

        if minimize and species and path_mode == "H":
            heavy_idx = [i for i, sp in enumerate(species) if sp != "H"]
            if heavy_idx:
                hadj = {i: [] for i in heavy_idx}
                for a in range(len(heavy_idx)):
                    i = heavy_idx[a]
                    ci = np.array(coords[i])
                    for b in range(a + 1, len(heavy_idx)):
                        j = heavy_idx[b]
                        d = np.linalg.norm(ci - np.array(coords[j]))
                        if self.is_valid_bond(species[i], species[j], d):
                            hadj[i].append(j)
                            hadj[j].append(i)

                local_nodes = {local[g] for g in core_nodes if g in local}
                organic = [i for i in heavy_idx if i not in local_nodes]
                organic_set = set(organic)

                comps = []
                vis = set()
                for i in organic:
                    if i in vis:
                        continue
                    q = deque([i])
                    vis.add(i)
                    comp = {i}
                    while q:
                        u = q.popleft()
                        for v in hadj[u]:
                            if v in organic_set and v not in vis:
                                vis.add(v)
                                comp.add(v)
                                q.append(v)
                    comps.append(comp)

                best = None
                best_key = None
                for comp in comps:
                    touch = 0
                    bterm = 0
                    for u in comp:
                        if any(v in local_nodes for v in hadj[u]):
                            touch += 1
                        if species[u] == "B":
                            bterm += 1
                    key = (touch, bterm, len(comp))
                    if best_key is None or key > best_key:
                        best_key = key
                        best = comp

                keep_heavy = set(local_nodes)
                if best is not None:
                    keep_heavy |= set(best)

                # Preserve Si/B attached to retained phenyl carbons.
                for i in heavy_idx:
                    if species[i] not in {"Si", "B"}:
                        continue
                    if i in keep_heavy or any((nb in keep_heavy and species[nb] == "C") for nb in hadj.get(i, [])):
                        keep_heavy.add(i)

                keep = set(keep_heavy)
                for i, sp in enumerate(species):
                    if sp != "H":
                        continue
                    ci = np.array(coords[i])
                    for j in keep_heavy:
                        if j >= len(coords):
                            continue
                        d = np.linalg.norm(ci - np.array(coords[j]))
                        if self.is_valid_bond("H", species[j], d):
                            keep.add(i)
                            break

                species = [x for i, x in enumerate(species) if i in keep]
                coords = [x for i, x in enumerate(coords) if i in keep]
                capped_h_flags = [x for i, x in enumerate(capped_h_flags) if i in keep]

        if minimize and species and path_mode != "H":
            # COF minimize target:
            # 1) keep one whole linker branch
            # 2) for other branches keep only first benzene ring near node
            heavy_idx = [i for i, sp in enumerate(species) if sp != "H"]
            if heavy_idx:
                hset = set(heavy_idx)
                hadj = {i: [] for i in heavy_idx}
                for a in range(len(heavy_idx)):
                    i = heavy_idx[a]
                    ci = np.array(coords[i])
                    for b in range(a + 1, len(heavy_idx)):
                        j = heavy_idx[b]
                        d = np.linalg.norm(ci - np.array(coords[j]))
                        if self.is_valid_bond(species[i], species[j], d):
                            hadj[i].append(j)
                            hadj[j].append(i)

                local_nodes = {local[g] for g in core_nodes if g in local}
                organic = [i for i in heavy_idx if i not in local_nodes]
                organic_set = set(organic)

                # Organic connected components (excluding node atoms).
                comps = []
                vis = set()
                for i in organic:
                    if i in vis:
                        continue
                    q = deque([i])
                    vis.add(i)
                    comp = {i}
                    while q:
                        u = q.popleft()
                        for v in hadj[u]:
                            if v in organic_set and v not in vis:
                                vis.add(v)
                                comp.add(v)
                                q.append(v)
                    comps.append(comp)

                # Score each component by node attachments.
                comp_info = []
                for comp in comps:
                    touching_nodes = set()
                    bridge_atoms = set()
                    for u in comp:
                        for v in hadj[u]:
                            if v in local_nodes:
                                touching_nodes.add(v)
                                bridge_atoms.add(u)
                    comp_info.append((comp, touching_nodes, bridge_atoms))

                # Choose whole linker branch(es) to keep fully.
                # For layered Path B systems, keep one full branch per heavy
                # layer component so one dimer side is not over-trimmed.
                primary_indices = set()
                if comp_info:
                    if path_mode == "B":
                        heavy_comp_id = {}
                        vis_h = set()
                        comp_id = 0
                        for seed in heavy_idx:
                            if seed in vis_h:
                                continue
                            qh = deque([seed])
                            vis_h.add(seed)
                            while qh:
                                u = qh.popleft()
                                heavy_comp_id[u] = comp_id
                                for v in hadj.get(u, []):
                                    if v not in vis_h:
                                        vis_h.add(v)
                                        qh.append(v)
                            comp_id += 1

                        best_by_layer = {}
                        for idx, (comp, touching_nodes, bridge_atoms) in enumerate(comp_info):
                            layer_ids = [heavy_comp_id.get(u) for u in comp]
                            layer_ids = [x for x in layer_ids if x is not None]
                            layer_id = layer_ids[0] if layer_ids else idx
                            key = (len(touching_nodes), len(comp))
                            if layer_id not in best_by_layer or key > best_by_layer[layer_id][0]:
                                best_by_layer[layer_id] = (key, idx)
                        primary_indices = {idx for _, idx in best_by_layer.values()}
                    else:
                        primary_idx = max(range(len(comp_info)), key=lambda idx: (len(comp_info[idx][1]), len(comp_info[idx][0])))
                        primary_indices = {primary_idx}

                    keep_heavy = set(local_nodes)
                    for idx in primary_indices:
                        keep_heavy |= set(comp_info[idx][0])
                else:
                    keep_heavy = set(local_nodes) if local_nodes else {heavy_idx[0]}

                def find_six_cycle(comp, bridge_atoms):
                    carbon = {u for u in comp if species[u] == "C"}
                    if len(carbon) < 6:
                        return set()
                    cadj = {u: [v for v in hadj[u] if v in carbon] for u in carbon}

                    seeds = [u for u in bridge_atoms if u in carbon]
                    if not seeds:
                        seeds = list(carbon)

                    def dfs(start, cur, path, used):
                        if len(path) == 6:
                            if start in cadj[cur]:
                                return list(path)
                            return None
                        for nb in cadj[cur]:
                            if nb in used:
                                continue
                            used.add(nb)
                            path.append(nb)
                            got = dfs(start, nb, path, used)
                            if got is not None:
                                return got
                            path.pop()
                            used.remove(nb)
                        return None

                    for st in seeds:
                        got = dfs(st, st, [st], {st})
                        if got is not None:
                            return set(got)
                    return set()

                # For non-primary branches keep first benzene ring only.
                for comp_idx, (comp, touching_nodes, bridge_atoms) in enumerate(comp_info):
                    if comp_idx in primary_indices:
                        continue
                    ring = find_six_cycle(comp, bridge_atoms)
                    if ring:
                        keep_heavy |= ring
                    else:
                        # Fallback if no clear benzene ring found: keep up to
                        # six nearest carbons from bridge atoms.
                        seeds = list(bridge_atoms) if bridge_atoms else list(comp)[:1]
                        q = deque(seeds)
                        dist = {u: 0 for u in seeds}
                        seen = set(seeds)
                        carbons = []
                        while q and len(carbons) < 6:
                            u = q.popleft()
                            if u in comp and species[u] == "C":
                                carbons.append(u)
                            for v in hadj[u]:
                                if v in comp and v not in seen:
                                    seen.add(v)
                                    dist[v] = dist[u] + 1
                                    q.append(v)
                        keep_heavy |= set(carbons)

                # Preserve adjacent C atoms for Path A COFs (e.g., COF-102) so
                # linker carbons are not over-pruned before capping.
                if path_mode == "A":
                    for cidx in heavy_idx:
                        if species[cidx] != "C" or cidx in keep_heavy:
                            continue
                        if any((nb in keep_heavy and species[nb] in {"B", "O", "C"}) for nb in hadj.get(cidx, [])):
                            keep_heavy.add(cidx)

                # Preserve N atoms adjacent to kept carbon fragments (important
                # for porphyrinic / imine motifs in COF-3xx), then add capping H
                # if those N become terminal after trimming.
                for nidx in heavy_idx:
                    if species[nidx] != "N" or nidx in keep_heavy:
                        continue
                    if any((nb in keep_heavy and species[nb] in {"C", "N"}) for nb in hadj[nidx]):
                        keep_heavy.add(nidx)

                # Preserve Si attached to retained phenyl carbons.
                for i in heavy_idx:
                    if i >= len(species) or species[i] != "Si":
                        continue
                    if i in keep_heavy or any((nb in keep_heavy and species[nb] == "C") for nb in hadj.get(i, [])):
                        keep_heavy.add(i)

                # Boundary chemistry rule for minimized COFs:
                # 1) Keep O on linker edge.
                # 2) Keep B on node-open side.
                node_region = set(local_nodes)
                # linker-edge O: O attached to kept linker carbon-like atom.
                for i in heavy_idx:
                    if i in keep_heavy or species[i] != "O":
                        continue
                    if any((nb in keep_heavy and nb not in node_region and species[nb] in {"C", "N", "O"}) for nb in hadj.get(i, [])):
                        keep_heavy.add(i)

                # node-open B: B attached to kept node-side atoms.
                for i in heavy_idx:
                    if i in keep_heavy or species[i] != "B":
                        continue
                    if any((nb in keep_heavy and nb in node_region and species[nb] in {"O", "B", "C"}) for nb in hadj.get(i, [])):
                        keep_heavy.add(i)

                # General hetero retention near kept chemistry.
                for i in heavy_idx:
                    if i in keep_heavy:
                        continue
                    if species[i] not in {"O", "B"}:
                        continue
                    if any((nb in keep_heavy and species[nb] in {"C", "B", "O", "N", "Si"}) for nb in hadj.get(i, [])):
                        keep_heavy.add(i)

                # Track how many heavy neighbors each kept atom loses during minimize trim.
                removed_nbr_count = {}
                for ii in keep_heavy:
                    removed_nbr_count[ii] = sum(1 for nb in hadj.get(ii, []) if nb not in keep_heavy)

                # Keep hydrogens bonded to retained heavy atoms.
                keep = set(keep_heavy)
                for i, sp in enumerate(species):
                    if sp != "H":
                        continue
                    ci = np.array(coords[i])
                    for j in keep_heavy:
                        d = np.linalg.norm(ci - np.array(coords[j]))
                        if self.is_valid_bond("H", species[j], d):
                            keep.add(i)
                            break

                kept_idx = [i for i in range(len(species)) if i in keep]
                old_to_new = {old_i: new_i for new_i, old_i in enumerate(kept_idx)}
                species = [x for i, x in enumerate(species) if i in keep]
                coords = [x for i, x in enumerate(coords) if i in keep]
                capped_h_flags = [x for i, x in enumerate(capped_h_flags) if i in keep]

                # Cap only carbons that became dangling due to minimize trim.
                for old_i, n_removed in removed_nbr_count.items():
                    if n_removed <= 0:
                        continue
                    new_i = old_to_new.get(old_i)
                    if new_i is None:
                        continue
                    if species[new_i] != "C":
                        continue

                    # Current coordination in trimmed fragment
                    cpos = np.array(coords[new_i])
                    nbs = []
                    for j in range(len(species)):
                        if j == new_i:
                            continue
                        d = np.linalg.norm(cpos - np.array(coords[j]))
                        if self.is_valid_bond("C", species[j], d):
                            nbs.append(j)

                    cur_deg = len(nbs)
                    deficit = max(0, 4 - cur_deg)
                    n_cap = min(n_removed, deficit)
                    if n_cap <= 0:
                        continue

                    base = np.zeros(3)
                    if nbs:
                        for nb in nbs:
                            base -= (np.array(coords[nb]) - cpos)
                    else:
                        base = np.array([1.0, 0.0, 0.0])

                    for _ in range(n_cap):
                        self._place_capping_h_relaxing(new_i, base, self.cap_bond_length("C"), species, coords, capped_h_flags=capped_h_flags)

                # Post-trim N capping: if retained N has low retained valence,
                # place one H opposite to kept neighbors.
                hset2 = [i for i, sp in enumerate(species) if sp != "H"]
                hadj2 = {i: [] for i in hset2}
                for a in range(len(hset2)):
                    i = hset2[a]
                    ci = np.array(coords[i])
                    for b in range(a + 1, len(hset2)):
                        j = hset2[b]
                        d = np.linalg.norm(ci - np.array(coords[j]))
                        if self.is_valid_bond(species[i], species[j], d):
                            hadj2[i].append(j)
                            hadj2[j].append(i)

                for i, sp in list(enumerate(species)):
                    if sp != "N":
                        continue
                    kept_nbs = hadj2.get(i, [])
                    if len(kept_nbs) >= 2:
                        continue
                    # Counting heavy neighbours alone mistakes an already
                    # complete nitrogen for an under-coordinated one. After an
                    # azine N-N cut, 1223's terminal nitrogen holds a C=N (bond
                    # order 2) plus the hydrogen that capped it earlier in this
                    # same pass: one heavy neighbour, but a full valence of 3.
                    # Capping it again produced the iminium N(C)(H)(H). Score
                    # real bond order, as every other capper here does.
                    if self._local_valence_used(i, species, coords) >= 3:
                        continue
                    base = np.zeros(3)
                    if kept_nbs:
                        for nb in kept_nbs:
                            base -= (np.array(coords[nb]) - np.array(coords[i]))
                    else:
                        base = np.array([1.0, 0.0, 0.0])
                    self.place_capping_h(i, base, self.cap_bond_length("N"), species, coords, min_hh=1.5, capped_h_flags=capped_h_flags)

        # Final minimize Si/B capping: cap undercoordinated Si/B with one H.
        if minimize and species:
            hidx = [i for i, sp in enumerate(species) if sp != "H"]
            hadj_si = {i: [] for i in hidx}
            for a in range(len(hidx)):
                i = hidx[a]
                ci = np.array(coords[i])
                for b in range(a + 1, len(hidx)):
                    j = hidx[b]
                    d = np.linalg.norm(ci - np.array(coords[j]))
                    if self.is_valid_bond(species[i], species[j], d):
                        hadj_si[i].append(j)
                        hadj_si[j].append(i)

            for i, sp in list(enumerate(species)):
                if sp not in {"Si", "B"}:
                    continue
                hcut = 1.7 if sp == "Si" else 1.5
                has_h = any(species[j] == "H" and np.linalg.norm(np.array(coords[i]) - np.array(coords[j])) <= hcut for j in range(len(species)))
                if has_h:
                    continue
                kept_nbs = hadj_si.get(i, [])
                target_val = 4 if sp == "Si" else 3
                if len(kept_nbs) >= target_val:
                    continue
                base = np.zeros(3)
                if kept_nbs:
                    for nb in kept_nbs:
                        base -= (np.array(coords[nb]) - np.array(coords[i]))
                else:
                    base = np.array([1.0, 0.0, 0.0])
                self.place_capping_h(i, base, self.cap_bond_length(sp), species, coords, min_hh=1.5, capped_h_flags=capped_h_flags)

        # Keep a single connected component for Path A.
        # For Path B (stacked dimer-like layers), keep both principal layers.
        if species:
            adj = [[] for _ in range(len(species))]
            for i in range(len(species)):
                ci = np.array(coords[i])
                for j in range(i + 1, len(species)):
                    d = np.linalg.norm(ci - np.array(coords[j]))
                    if self.is_valid_bond(species[i], species[j], d):
                        adj[i].append(j)
                        adj[j].append(i)
            comps = []
            vis = set()
            for i in range(len(species)):
                if i in vis:
                    continue
                q = deque([i])
                vis.add(i)
                comp = {i}
                while q:
                    u = q.popleft()
                    for v in adj[u]:
                        if v not in vis:
                            vis.add(v)
                            comp.add(v)
                            q.append(v)
                comps.append(comp)
            if len(comps) > 1:
                def comp_key(comp):
                    ns = node_species if node_species else {"B", "O"}
                    node_ct = sum(1 for k in comp if species[k] in ns)
                    return (node_ct, len(comp))
                if path_mode == "B":
                    ranked = sorted(comps, key=comp_key, reverse=True)
                    layer_mode = getattr(self, "layer_mode", "auto")
                    keep_n = 1 if layer_mode == "monomer" else 2
                    keep = set().union(*ranked[:keep_n])
                    if keep_n == 2 and len(ranked) >= 2:
                        # Path B already carries its second layer as a kept
                        # component; it must not be duplicated again below.
                        dimer_already_built = True
                else:
                    keep = max(comps, key=comp_key)
                species = [x for i, x in enumerate(species) if i in keep]
                coords = [x for i, x in enumerate(coords) if i in keep]
                capped_h_flags = [x for i, x in enumerate(capped_h_flags) if i in keep]

        if single_block_keep_heavy and getattr(self, "layer_mode", "auto") == "dimer":
            layer_vec = locals().get("single_block_layer_vec")
            if layer_vec is not None:
                self.partner_vec = np.array(layer_vec, dtype=float)
                base_species = list(species)
                base_coords = [np.array(c, dtype=float) for c in coords]
                base_flags = list(capped_h_flags)
                species = base_species + base_species
                coords = base_coords + [c + np.array(layer_vec, dtype=float) for c in base_coords]
                capped_h_flags = base_flags + base_flags
                dimer_already_built = True

        self._drop_clipped_ring_stubs(species, coords, capped_h_flags)
        self._cap_severed_double_bond_sites(species, coords, capped_h_flags)
        self._cap_open_oxygens(species, coords, capped_h_flags)
        capped_h_indices = [i for i, is_cap in enumerate(capped_h_flags) if is_cap and species[i] == "H"]
        self.optimize_capped_h_geometry_only(species, coords, capped_h_indices)
        # Caps on neighbouring cut sites are placed independently and can be
        # aimed into the same pocket, so they are separated here - before any
        # second layer is built, so the layer is duplicated from a monomer that
        # is already clear of itself.
        self._relieve_cap_clashes(species, coords, capped_h_indices,
                                  capped_h_flags=capped_h_flags)
        _label = str(output_path or 'cof_fragment')

        # Global layered-COF rule for the Path A/B/C/D branch, mirroring the
        # rule already used on Path J: when the shortest lattice axis falls in
        # the pi-stacking window the structure is a stacked 2D COF, so the
        # fragment gets a second layer and therefore carries the interlayer
        # environment. Without this, layered COFs that reach a fallback path
        # (e.g. Path A single node, Path D porphyrin core) silently came out as
        # monomers even though their parent is clearly layered.
        #
        # Duplicating *after* capping and the odd-electron fix, exactly as
        # Path J does, guarantees the second layer is an exact translation of
        # one fully QM-ready monomer: identical capping in both layers, and an
        # even electron count preserved by construction.
        layer_mode = getattr(self, "layer_mode", "auto")
        if layer_mode != "monomer" and not dimer_already_built and len(species) > 0:
            partner = self._find_stacked_partner(
                struct, species, coords, cap_flags=list(capped_h_flags))
            if partner is not None:
                self.partner_op = partner
                self.partner_vec = partner[1] if np.allclose(partner[0], np.eye(3)) else None
                base_species = list(species)
                base_coords = [np.array(c, dtype=float) for c in coords]
                species = base_species + base_species
                coords = base_coords + self._apply_partner_op(partner, base_coords)
                capped_h_indices = list(capped_h_indices) + [
                    i + len(base_species) for i in capped_h_indices
                ]
                self._relieve_cap_clashes(species, coords, capped_h_indices)

        # Parity is checked on the FINAL system, after any second layer has
        # been added. A monomer with an odd electron count doubles to an even
        # one, so running this before duplication makes the repair mutilate a
        # cap to solve a problem the emitted dimer does not have - that is what
        # stripped the hydrogen off 167's aldimine and left a nitrogen with a
        # single bond that RDKit cannot even assign a valence to.
        species, coords, capped_h_indices = self.fix_odd_electron_multiplicity(
            species, coords, capped_h_indices, label=_label
        )

        print(f"Final size: {len(species)} atoms")
        mol = Molecule(species, coords)
        if output_path:
            mol.to(filename=output_path, fmt="xyz")
            print(f"Saved: {output_path}")
        return FragmentResult(species=species, coords=coords,
                              capped_h=list(capped_h_indices))


# ---------------------------------------------------------------------------
# MacromolFragmenter — sliding-window fragmenter for single-chain PDB structures
# ---------------------------------------------------------------------------

class MacromolFragmenter(BaseFragmenter):
    """Sliding-window fragmenter for biological macromolecules (PDB format).

    Strategy
    --------
    - Parse residues from a PDB ATOM record chain.
    - Slide a window of ``window_size`` residues along the sequence with
      ``stride`` residue steps.
    - For each window:
        * Collect all heavy atoms from the selected residues.
        * Add geometry-estimated H atoms for every heavy atom using standard
          bond lengths and idealized angles (no external force-field needed).
        * Cap the N-terminal cut with an ACE group (CH3-C(=O)-) attached to
          the window's first backbone N.
        * Cap the C-terminal cut with an NME group (-NH-CH3) attached to the
          window's last backbone C.
        * Write the window as an XYZ file.
    - Write a summary CSV with residue range, sequence, and atom counts.

    Parameters
    ----------
    window_size : int
        Number of residues per fragment window (default 5).
    stride : int
        Step size in residues between consecutive windows (default 1).

    H atoms are added **only** at the two severed peptide bonds (a single H cap
    on the N-terminal cut, and a single H cap on the C-terminal cut). Interior
    heavy atoms are taken directly from the PDB coordinates and are not modified.
    """

    # Standard covalent radii (Å) for bio elements
    COV_RAD = {
        "H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66,
        "S": 1.05, "P": 1.07, "Se": 1.20,
    }

    # Ideal bond lengths (Å) used when adding H atoms
    _BL = {"C": 1.09, "N": 1.01, "O": 0.96, "S": 1.34}

    # Expected heavy-atom valence for H-addition counting
    _VALENCE = {"C": 4, "N": 3, "O": 2, "S": 2}

    # Backbone atom names (PDB naming)
    _BACKBONE = {"N", "CA", "C", "O", "OXT"}

    # Three-letter → one-letter amino acid code
    _AA1 = {
        "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
        "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
        "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
        "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
        "HSD": "H", "HSE": "H", "HSP": "H", "HIE": "H", "HID": "H",
        "HIP": "H", "MSE": "M", "SEC": "U",
    }

    def __init__(self, window_size=5, stride=1, use_pdbfixer=True, ph=7.0):
        """Initialise the fragmenter.

        Parameters
        ----------
        window_size : int
            Number of residues per sliding window (default 5).
        stride : int
            Step size in residues between consecutive windows (default 1).
        use_pdbfixer : bool
            If True (default), run PDBFixer on the input PDB before parsing
            to add missing heavy atoms and hydrogens.  Requires the
            ``pdbfixer`` and ``openmm`` packages.
        ph : float
            pH used by PDBFixer when adding missing hydrogens (default 7.0).
        """
        super().__init__(radius=0.0)
        if window_size < 1:
            raise ValueError("window_size must be >= 1")
        if stride < 1:
            raise ValueError("stride must be >= 1")
        self.window_size = int(window_size)
        self.stride = int(stride)
        self.use_pdbfixer = bool(use_pdbfixer)
        self.ph = float(ph)

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def extract(self, pdb_path, output_dir=None, chain=None, write_files=True):
        """Fragment a PDB file into sliding-window XYZ files.

        Parameters
        ----------
        pdb_path : str | Path
            Path to the input PDB file.
        output_dir : str | Path | None
            Directory for output XYZ files and summary CSV.
            Defaults to a ``bio_fragments/`` sub-folder next to the PDB.
        chain : str | None
            Chain ID to extract (e.g. ``"B"``).  If None, the first chain
            with ATOM records is used.
        write_files : bool
            If True, write out individual XYZ files and a summary CSV.
            If False, only return the FragmentResult objects without writing files.

        Returns
        -------
        list[FragmentResult]
            One entry per window.
        """
        pdb_path = Path(pdb_path)
        if write_files:
            if output_dir is None:
                output_dir = pdb_path.parent / "bio_fragments"
            output_dir = Path(output_dir)
            output_dir.mkdir(parents=True, exist_ok=True)

        # --- optional PDBFixer pre-processing ----------------------------
        parse_path = pdb_path
        pdb_has_h = False          # True once PDBFixer has added H atoms
        temp_fixed_path = None
        if self.use_pdbfixer:
            fixed_pdb_str = self._fix_with_pdbfixer(pdb_path, self.ph)
            if fixed_pdb_str is not None:
                if write_files:
                    fixed_path = output_dir / (pdb_path.stem + "_fixed.pdb")
                    fixed_path.write_text(fixed_pdb_str)
                    parse_path = fixed_path
                    print(f"PDBFixer: fixed PDB written to {fixed_path.name}")
                else:
                    temp_fixed_path = pdb_path.parent / f".{pdb_path.stem}_fixed.pdb"
                    temp_fixed_path.write_text(fixed_pdb_str)
                    parse_path = temp_fixed_path
                pdb_has_h = True
            else:
                print("PDBFixer unavailable or failed — using original PDB.")
        # -----------------------------------------------------------------

        try:
            residues = self._parse_pdb(parse_path, chain=chain, keep_h=pdb_has_h)
            if not residues:
                raise ValueError(f"No ATOM records found in {pdb_path} (chain={chain!r})")

            stem = pdb_path.stem
            results = []
            csv_rows = [["window", "res_start", "res_end", "sequence",
                         "n_residues", "n_heavy", "n_total", "xyz_file"]]

            n_res = len(residues)
            win_idx = 0
            start = 0
            seen_keys = set()
            while start < n_res:
                end = min(start + self.window_size, n_res)
                window_res = residues[start:end]

                species, coords, capped_h_flags = self._build_window(
                    window_res,
                    is_nterm=(start == 0),
                    is_cterm=(end == n_res),
                )

                res_ids   = [r["res_seq"] for r in window_res]
                res_names = [r["res_name"] for r in window_res]
                seq1 = "".join(self._AA1.get(rn, "X") for rn in res_names)
                n_heavy = sum(1 for s in species if s != "H")

                key = MOFFragmenter._species_coords_unique_key(species, coords, decimals=1)
                if key in seen_keys:
                    print(
                        f"Window {win_idx:3d}  res {res_ids[0]:3d}-{res_ids[-1]:<3d}"
                        f"  seq={seq1}  (Skipped, duplicate)"
                    )
                    csv_rows.append([
                        win_idx, res_ids[0], res_ids[-1], seq1,
                        len(window_res), n_heavy, len(species), "duplicate",
                    ])
                else:
                    seen_keys.add(key)
                    fname = f"{stem}_w{win_idx:03d}_r{res_ids[0]}-{res_ids[-1]}.xyz"

                    if write_files:
                        out_path = output_dir / fname
                        # write XYZ
                        mol = Molecule(species, coords)
                        mol.to(filename=str(out_path), fmt="xyz")
                        print(
                            f"Window {win_idx:3d}  res {res_ids[0]:3d}-{res_ids[-1]:3d}"
                            f"  seq={seq1}  heavy={n_heavy}  total={len(species)}"
                            f"  → {out_path.name}"
                        )
                    else:
                        print(
                            f"Window {win_idx:3d}  res {res_ids[0]:3d}-{res_ids[-1]:3d}"
                            f"  seq={seq1}  heavy={n_heavy}  total={len(species)}"
                        )

                    csv_rows.append([
                        win_idx, res_ids[0], res_ids[-1], seq1,
                        len(window_res), n_heavy, len(species), fname,
                    ])
                    results.append(FragmentResult(species=species, coords=coords))

                win_idx += 1
                start += self.stride
                if end == n_res:
                    break  # last window already processed

            if write_files:
                # write summary CSV
                csv_path = output_dir / f"{stem}_windows.csv"
                with open(csv_path, "w") as fh:
                    for row in csv_rows:
                        fh.write(",".join(str(v) for v in row) + "\n")
                print(f"\nSummary CSV: {csv_path}")
                print(f"Total windows: {len(results)}")
            
            return results

        finally:
            if temp_fixed_path and temp_fixed_path.exists():
                try:
                    temp_fixed_path.unlink()
                except Exception:
                    pass

    # ------------------------------------------------------------------
    # PDBFixer pre-processing
    # ------------------------------------------------------------------

    @staticmethod
    def _fix_with_pdbfixer(pdb_path, ph=7.0):
        """Run PDBFixer on *pdb_path* and return the fixed PDB as a string.

        Performs, in order:
        1. Find and fill missing residues in loops/termini.
        2. Find and add missing heavy atoms (side-chain and backbone).
        3. Add missing hydrogen atoms at the requested pH.

        Returns the fixed PDB text as a ``str``, or ``None`` if PDBFixer or
        OpenMM is not installed or if fixing fails for any reason.
        """
        try:
            import io
            from pdbfixer import PDBFixer
            from openmm.app import PDBFile
        except ImportError:
            return None

        try:
            fixer = PDBFixer(filename=str(pdb_path))

            # Fill in missing residues (inserts template coords for gaps)
            fixer.findMissingResidues()
            # Find and add missing heavy atoms (e.g. incomplete side chains)
            fixer.findMissingAtoms()
            fixer.addMissingAtoms()
            # Add H at the requested pH
            fixer.addMissingHydrogens(pH=ph)

            buf = io.StringIO()
            PDBFile.writeFile(fixer.topology, fixer.positions, buf)
            return buf.getvalue()

        except Exception as exc:
            print(f"PDBFixer warning: {exc}  — continuing without fixing.")
            return None

    # ------------------------------------------------------------------
    # PDB parser
    # ------------------------------------------------------------------

    def _parse_pdb(self, pdb_path, chain=None, keep_h=False):
        """Return ordered list of residue dicts from ATOM records.

        Each dict has keys: ``res_seq``, ``res_name``, ``chain_id``,
        ``atoms``  (list of ``{"name", "element", "coord"}``).

        Parameters
        ----------
        keep_h : bool
            If True, include H atoms found in the PDB (e.g. from a PDBFixer
            fixed file).  Default False (skip all H).
        """
        raw = {}        # (chain_id, res_seq, ins_code) → residue dict
        order = []      # insertion-ordered keys

        with open(pdb_path) as fh:
            for line in fh:
                rec = line[:6].strip()
                if rec not in ("ATOM", "HETATM"):
                    continue
                # PDB column layout (1-indexed in spec, 0-indexed here)
                chain_id  = line[21]
                res_name  = line[17:20].strip()
                try:
                    res_seq = int(line[22:26].strip())
                except ValueError:
                    continue
                ins_code  = line[26]
                atom_name = line[12:16].strip()
                try:
                    x = float(line[30:38])
                    y = float(line[38:46])
                    z = float(line[46:54])
                except ValueError:
                    continue
                # element column (cols 77-78, 0-indexed 76-77)
                element = line[76:78].strip() if len(line) >= 78 else ""
                if not element:
                    # fall back: first character of atom name that is alphabetic
                    element = "".join(c for c in atom_name if c.isalpha())[:1]
                element = element.capitalize()

                # Skip H atoms from original PDB (no H) unless the file was
                # produced by PDBFixer, in which case keep_h=True is passed.
                if not keep_h and (element == "H" or atom_name.startswith("H")):
                    continue
                # Skip water, metals, HETATM non-amino-acids
                if rec == "HETATM" and res_name not in self._AA1:
                    continue

                key = (chain_id, res_seq, ins_code)
                if key not in raw:
                    raw[key] = {
                        "chain_id": chain_id,
                        "res_seq": res_seq,
                        "res_name": res_name,
                        "atoms": [],
                    }
                    order.append(key)
                raw[key]["atoms"].append({
                    "name": atom_name,
                    "element": element,
                    "coord": np.array([x, y, z], dtype=float),
                })

        # select chain
        if chain is None:
            # pick chain with the most residues
            from collections import Counter
            cnt = Counter(k[0] for k in order)
            if not cnt:
                return []
            chain = cnt.most_common(1)[0][0]

        residues = [raw[k] for k in order if k[0] == chain]
        return residues

    # ------------------------------------------------------------------
    # Window assembly
    # ------------------------------------------------------------------

    def _build_window(self, window_res, is_nterm=False, is_cterm=False):
        """Collect atoms, add H, add ACE/NME caps.

        Returns (species, coords, capped_h_flags).
        """
        species: list = []
        coords:  list = []
        capped_h_flags: list = []

        # 1) collect heavy atoms from each residue (coordinates taken directly
        #    from the PDB — no H added to interior atoms)
        for res in window_res:
            for atom in res["atoms"]:
                species.append(atom["element"])
                coords.append(atom["coord"].copy())
                capped_h_flags.append(False)

        # 2) Simple H cap at N-terminus of the window (if not the real N-term).
        #    Only the bond that was severed between the previous residue's C
        #    and this residue's N is capped.
        if not is_nterm:
            self._add_n_term_h_cap(window_res[0], species, coords, capped_h_flags)

        # 3) Simple H cap at C-terminus of the window (if not the real C-term).
        #    Only the bond that was severed between this residue's C and the
        #    next residue's N is capped.
        if not is_cterm:
            self._add_c_term_h_cap(window_res[-1], species, coords, capped_h_flags)

        # 4) Neutralize the fragment (adjust side-chain protonation states)
        species, coords, capped_h_flags = self._neutralize_window(species, coords, capped_h_flags)

        # 5) Ensure only a single connected component remains (remove floating molecules)
        species, coords, capped_h_flags = self.enforce_single_molecule(species, coords, capped_h_flags)

        # 6) geometry-clean only the cap H atoms (per project decision)
        cap_h_indices = [i for i, f in enumerate(capped_h_flags) if f and species[i] == "H"]
        self.optimize_capped_h_geometry_only(species, coords, cap_h_indices)
        species, coords, cap_h_indices = self.fix_odd_electron_multiplicity(species, coords, cap_h_indices, label='bio_fragment')

        return species, coords, capped_h_flags

    # ------------------------------------------------------------------
    # Neutralization
    # ------------------------------------------------------------------

    def _neutralize_window(self, species, coords, capped_h_flags):
        """Ensure the fragment is formally neutral by adding/removing H atoms.
        
        Uses a distance-based bond graph to detect common charged functional groups
        at pH 7 (carboxylates, ammonium, guanidinium, imidazolium) and adjusts
        their protonation state to neutral.
        """
        import numpy as np

        n = len(species)
        adj = {i: [] for i in range(n)}
        for i in range(n):
            ci = coords[i]
            for j in range(i + 1, n):
                d = float(np.linalg.norm(ci - coords[j]))
                if self.is_valid_bond(species[i], species[j], d):
                    adj[i].append(j)
                    adj[j].append(i)

        to_remove = set()
        to_add_sp = []
        to_add_co = []
        to_add_flags = []

        # 1. Carboxylates (-COO-) -> add H
        for i in range(n):
            if species[i] == "C":
                o_nbs = [j for j in adj[i] if species[j] == "O"]
                if len(o_nbs) == 2 and len(adj[o_nbs[0]]) == 1 and len(adj[o_nbs[1]]) == 1:
                    o_idx = o_nbs[0]
                    c_pos = coords[i]
                    o_pos = coords[o_idx]
                    vec = o_pos - c_pos
                    if np.linalg.norm(vec) < 1e-6:
                        continue
                    vec /= np.linalg.norm(vec)
                    e1, e2 = self._orthonormal_basis(vec)
                    angle = np.deg2rad(109.5)
                    dv = np.cos(angle) * vec + np.sin(angle) * e1
                    dv /= np.linalg.norm(dv)
                    h_pos = o_pos + 0.96 * dv
                    
                    to_add_sp.append("H")
                    to_add_co.append(h_pos)
                    to_add_flags.append(True) # Flag as cap to optimize its angle
                    adj[o_idx].append(-1) # Prevent double processing

        # 2. Ammonium (-NH3+) -> remove one H
        for i in range(n):
            if species[i] == "N" and len(adj[i]) == 4:
                h_nbs = [j for j in adj[i] if species[j] == "H"]
                if len(h_nbs) >= 1:
                    to_remove.add(h_nbs[0])

        # 3. Guanidinium (Arg) -> remove one H
        for i in range(n):
            if species[i] == "C":
                n_nbs = [j for j in adj[i] if species[j] == "N"]
                if len(n_nbs) == 3:
                    n_h_nbs = []
                    for n_idx in n_nbs:
                        n_h_nbs.extend([j for j in adj[n_idx] if species[j] == "H"])
                    if len(n_h_nbs) == 5:
                        for n_idx in n_nbs:
                            hs = [j for j in adj[n_idx] if species[j] == "H"]
                            if len(hs) == 2:
                                to_remove.add(hs[0])
                                break

        # 4. Imidazolium (Protonated His) -> remove one H
        his_n = []
        for i in range(n):
            if species[i] == "N" and len(adj[i]) == 3:
                c_nbs = [j for j in adj[i] if species[j] == "C"]
                h_nbs = [j for j in adj[i] if species[j] == "H"]
                if len(c_nbs) == 2 and len(h_nbs) == 1:
                    his_n.append((i, h_nbs[0]))
        
        for idx1, (n1, h1) in enumerate(his_n):
            for idx2 in range(idx1 + 1, len(his_n)):
                n2, h2 = his_n[idx2]
                common_c = set(adj[n1]).intersection(adj[n2])
                if common_c and any(species[c] == "C" for c in common_c):
                    to_remove.add(h2)

        if to_remove:
            keep = [i for i in range(n) if i not in to_remove]
            species = [species[i] for i in keep]
            coords = [coords[i] for i in keep]
            capped_h_flags = [capped_h_flags[i] for i in keep]

        if to_add_sp:
            species.extend(to_add_sp)
            coords.extend(to_add_co)
            capped_h_flags.extend(to_add_flags)

        return species, coords, capped_h_flags

    # ------------------------------------------------------------------
    # Hydrogen addition
    # ------------------------------------------------------------------

    def _build_bond_graph(self, species, coords):
        """Return adjacency dict of heavy-atom indices."""
        n = len(species)
        adj = {i: [] for i in range(n)}
        for i in range(n):
            if species[i] == "H":
                continue
            ci = coords[i]
            for j in range(i + 1, n):
                if species[j] == "H":
                    continue
                d = float(np.linalg.norm(ci - coords[j]))
                if self.is_valid_bond(species[i], species[j], d):
                    adj[i].append(j)
                    adj[j].append(i)
        return adj

    def _add_heavy_hydrogens(self, species, coords, capped_h_flags):
        """Add geometry-estimated H atoms to all heavy atoms.

        Uses valence deficit: H_count = expected_valence − heavy_bond_count.
        H directions are placed using idealized tetrahedral/trigonal geometry.
        """
        # snapshot of heavy-atom-only list for adjacency
        heavy_idx = [i for i, s in enumerate(species) if s != "H"]
        # build adjacency among heavy atoms
        adj: dict[int, list] = {i: [] for i in heavy_idx}
        for a, i in enumerate(heavy_idx):
            ci = coords[i]
            for b in range(a + 1, len(heavy_idx)):
                j = heavy_idx[b]
                d = float(np.linalg.norm(ci - coords[j]))
                if self.is_valid_bond(species[i], species[j], d):
                    adj[i].append(j)
                    adj[j].append(i)

        new_sp:    list = []
        new_co:    list = []
        new_flags: list = []

        for i in heavy_idx:
            el = species[i]
            expected = self._VALENCE.get(el, 0)
            if expected == 0:
                continue
            nbs = adj[i]
            n_h_needed = expected - len(nbs)
            if n_h_needed <= 0:
                continue

            bl = self._BL.get(el, 1.09)
            pi = coords[i]

            if len(nbs) == 0:
                # isolated atom — place H along x
                dirs = [np.array([1.0, 0.0, 0.0])]
            elif len(nbs) == 1:
                # one heavy neighbor: use tetrahedral/trigonal directions
                pj = coords[nbs[0]]
                u = pi - pj
                u /= np.linalg.norm(u)
                e1, e2 = self._orthonormal_basis(u)
                if el == "C" and expected == 3:
                    # sp2 — one H in plane, bisecting the 120° gap
                    dirs = [u]
                elif n_h_needed == 1:
                    # sp3-like: tetrahedral off-axis
                    angle = np.deg2rad(109.5)
                    dirs = [np.cos(angle) * u + np.sin(angle) * e1]
                else:
                    # sp3 with multiple H: distribute around axis
                    angle = np.deg2rad(109.5)
                    phi_step = 2 * np.pi / n_h_needed
                    dirs = []
                    for k in range(n_h_needed):
                        phi = k * phi_step
                        d = (np.cos(angle) * u
                             + np.sin(angle) * (np.cos(phi) * e1 + np.sin(phi) * e2))
                        dirs.append(d / np.linalg.norm(d))
            elif len(nbs) == 2:
                # two heavy neighbors: bisector direction (sp3) or anti-bisector (sp2)
                u1 = coords[nbs[0]] - pi
                u2 = coords[nbs[1]] - pi
                u1 /= np.linalg.norm(u1); u2 /= np.linalg.norm(u2)
                bisect = -(u1 + u2)
                nb = np.linalg.norm(bisect)
                if nb < 1e-8:
                    bisect, _ = self._orthonormal_basis(u1)
                else:
                    bisect /= nb
                if n_h_needed == 1:
                    dirs = [bisect]
                else:
                    e1, _ = self._orthonormal_basis(bisect)
                    ang = np.deg2rad(109.5)
                    phi_step = 2 * np.pi / n_h_needed
                    dirs = []
                    for k in range(n_h_needed):
                        phi = k * phi_step
                        d = np.cos(ang) * bisect + np.sin(ang) * np.cos(phi) * e1
                        d /= np.linalg.norm(d)
                        dirs.append(d)
            else:
                # 3+ neighbors: use sum-of-bonds direction
                nb_sum = np.zeros(3)
                for j in nbs:
                    v = coords[j] - pi
                    nb_sum += v / np.linalg.norm(v)
                anti = -nb_sum
                na = np.linalg.norm(anti)
                if na < 1e-8:
                    anti = np.array([0.0, 0.0, 1.0])
                else:
                    anti /= na
                dirs = [anti]

            for k, dv in enumerate(dirs[:n_h_needed]):
                dv = np.array(dv, dtype=float)
                dv /= np.linalg.norm(dv)
                hp = pi + bl * dv
                new_sp.append("H")
                new_co.append(hp)
                new_flags.append(False)   # native H, not a cap

        species.extend(new_sp)
        coords.extend(new_co)
        capped_h_flags.extend(new_flags)

    # ------------------------------------------------------------------
    # Simple H capping
    # ------------------------------------------------------------------

    def _get_backbone(self, res, *names):
        """Return coordinates of backbone atoms by PDB name."""
        result = {}
        for atom in res["atoms"]:
            if atom["name"] in names:
                result[atom["name"]] = atom["coord"]
        return result

    def _add_n_term_h_cap(self, first_res, species, coords, capped_h_flags):
        """Add a simple H cap to the N-terminal cut of the window.
        
        The H is placed along the CA -> N bond extended backwards.
        """
        bb = self._get_backbone(first_res, "N", "CA")
        if "N" not in bb or "CA" not in bb:
            return

        n_pos  = bb["N"]
        ca_pos = bb["CA"]

        # Direction from CA → N
        bond_vec = n_pos - ca_pos
        bond_len = np.linalg.norm(bond_vec)
        if bond_len < 1e-6:
            return
        u = bond_vec / bond_len

        # H placed 1.01 Å from N along the extension
        h_pos = n_pos + u * 1.01

        species.append("H")
        coords.append(h_pos)
        capped_h_flags.append(True)

    def _add_c_term_h_cap(self, last_res, species, coords, capped_h_flags):
        """Add a simple H cap to the C-terminal cut of the window.
        
        The H is placed along the CA -> C bond extended outward.
        """
        bb = self._get_backbone(last_res, "C", "CA")
        if "C" not in bb or "CA" not in bb:
            return

        c_pos  = bb["C"]
        ca_pos = bb["CA"]

        # Direction from CA → C
        bond_vec = c_pos - ca_pos
        bond_len = np.linalg.norm(bond_vec)
        if bond_len < 1e-6:
            return
        u = bond_vec / bond_len

        # H placed 1.09 Å from C along extension (typical C-H bond length)
        h_pos = c_pos + u * 1.09

        species.append("H")
        coords.append(h_pos)
        capped_h_flags.append(True)

    # ------------------------------------------------------------------
    # Parent pre-scan (macromolecule)
    # ------------------------------------------------------------------
    # Runs on the PDB as deposited, BEFORE PDBFixer, so it sees heavy atoms
    # only. That rules out two of the checks the COF and MOF versions make:
    # an X-ray PDB has no hydrogens at all, so `bare-carbon` would fire on
    # every carbon, and `isolated-atom` would fire on every water oxygen.
    # What is left are tests that need no hydrogen and that no chemistry can
    # produce.
    #
    # `close-contact` earns its place here for a reason specific to this
    # class: `_parse_pdb` ignores the altLoc column and keeps EVERY ATOM
    # record, so a structure refined with alternate conformers yields two
    # overlapping copies of each disordered atom, which then reach the
    # fragment. Catching that at the parent is the conservative answer until
    # the parser handles altLoc properly.
    #
    # THRESHOLDS ARE NOT CALIBRATED ON BIO DATA. Only two PDBs were available
    # (`test_on_bio_mol`), and both are clean - zero violations on every rule.
    # That shows the rules do not false-positive on good structures; it says
    # nothing about their sensitivity. The values are carried over from the
    # COF and MOF work, where they were measured, and are chosen to be
    # principled rather than statistical: no pair of atoms bonds below 0.90 A,
    # no C-C single bond reaches 1.80 A, no two oxygens sit 1.20 A apart.
    _BIO_PRESCAN_MIN_NONBONDED = 0.90
    _BIO_PRESCAN_MAX_CC = 1.80
    _BIO_PRESCAN_MAX_OO = 1.20
    # Selenium (selenomethionine) and arsenic (1BHL's CAS residue) appear in
    # deposited structures, so both are given their common maximum valence.
    _BIO_PRESCAN_VALENCE = {"H": 1, "B": 4, "C": 4, "N": 4, "O": 2, "F": 1,
                            "Si": 4, "P": 5, "S": 6, "Se": 6, "As": 5,
                            "Cl": 1, "Br": 1, "I": 1}

    def prescan_parent(self, pdb_path, max_report=6):
        """Return a list of (rule, detail) defects in a PDB parent.

        Takes the PDB path rather than a parsed structure: the bio path has
        no pymatgen Structure at this point, and the scan deliberately runs
        before PDBFixer.
        """
        import numpy as _np
        sym, xyz = [], []
        try:
            with open(pdb_path) as fh:
                for line in fh:
                    if line[:6].strip() not in ("ATOM", "HETATM"):
                        continue
                    element = line[76:78].strip() if len(line) >= 78 else ""
                    if not element:
                        element = "".join(c for c in line[12:16].strip()
                                          if c.isalpha())[:1]
                    element = element.capitalize()
                    if element == "H":
                        continue          # absent in X-ray; irrelevant here
                    try:
                        xyz.append([float(line[30:38]), float(line[38:46]),
                                    float(line[46:54])])
                    except ValueError:
                        continue
                    sym.append(element)
        except Exception as exc:                      # pragma: no cover
            return [("prescan-failed", f"could not read {pdb_path}: {exc}")]

        n = len(sym)
        if n == 0:
            return [("empty", "no ATOM/HETATM records")]
        coords = _np.asarray(xyz, dtype=float)

        try:
            from scipy.spatial import cKDTree
            pairs = cKDTree(coords).query_pairs(3.0)
        except Exception:                             # pragma: no cover
            pairs = {(i, j) for i in range(n) for j in range(i + 1, n)
                     if float(_np.linalg.norm(coords[i] - coords[j])) < 3.0}

        deg = [0] * n
        close, stretched, overlap_oo, duplicate = [], [], [], []
        for i, j in pairs:
            d = float(_np.linalg.norm(coords[i] - coords[j]))
            a, b = sym[i], sym[j]
            # Two heavy atoms of the SAME element this close are one atom
            # modelled twice, not a bond - but is_valid_bond calls a 0.45 A
            # C-C a bond, so without this test a duplicated carbon or nitrogen
            # slips past every other rule (verified: injecting one at 0.45 A
            # was missed until this was added). 0.85 A is the same figure
            # COFFragmenter._dedupe_superimposed_atoms already uses for
            # same-element duplicates.
            if a == b and d < 0.85:
                duplicate.append((i, j, d))
                continue
            if self.is_valid_bond(a, b, d):
                deg[i] += 1
                deg[j] += 1
                if a == "C" and b == "C" and d > self._BIO_PRESCAN_MAX_CC:
                    stretched.append((i, j, d))
                elif a == "O" and b == "O" and d < self._BIO_PRESCAN_MAX_OO:
                    overlap_oo.append((i, j, d))
            elif d < self._BIO_PRESCAN_MIN_NONBONDED:
                close.append((i, j, d))

        over = [
            (i, sym[i], deg[i]) for i in range(n)
            if sym[i] in self._BIO_PRESCAN_VALENCE
            and deg[i] > self._BIO_PRESCAN_VALENCE[sym[i]]
        ]

        def _pairs_txt(items):
            return ", ".join(f"{sym[i]}{i}-{sym[j]}{j} {d:.3f}A"
                             for i, j, d in items[:max_report]) + (
                f" (+{len(items) - max_report} more)" if len(items) > max_report else "")

        def _atoms_txt(items):
            return ", ".join(str(x) for x in items[:max_report]) + (
                f" (+{len(items) - max_report} more)" if len(items) > max_report else "")

        violations = []
        if duplicate:
            violations.append(("duplicate-atom",
                               f"{len(duplicate)} superimposed same-element heavy pair(s) "
                               f"under 0.85 A: {_pairs_txt(duplicate)}"))
        if close:
            violations.append(("close-contact",
                               f"{len(close)} non-bonded heavy pair(s) under "
                               f"{self._BIO_PRESCAN_MIN_NONBONDED:.2f} A "
                               f"(alternate conformers are kept, not merged): {_pairs_txt(close)}"))
        if over:
            violations.append(("over-coordinated",
                               f"{len(over)} heavy atom(s) beyond max valence: "
                               + _atoms_txt([f"{e}{i} has {d} bonds" for i, e, d in over])))
        if overlap_oo:
            violations.append(("overlapping-oxygens",
                               f"{len(overlap_oo)} O-O pair(s) under "
                               f"{self._BIO_PRESCAN_MAX_OO:.2f} A: {_pairs_txt(overlap_oo)}"))
        if stretched:
            violations.append(("stretched-CC",
                               f"{len(stretched)} C-C bond(s) over "
                               f"{self._BIO_PRESCAN_MAX_CC:.2f} A: {_pairs_txt(stretched)}"))
        return violations

    # ------------------------------------------------------------------
    # Bond validity (organic molecules only, no metals)
    # ------------------------------------------------------------------

    def is_valid_bond(self, s1, s2, dist):
        r1 = self.COV_RAD.get(s1, 0.77)
        r2 = self.COV_RAD.get(s2, 0.77)
        if s1 == "H" and s2 == "H":
            return dist < 0.9
        cutoff = 1.3 * (r1 + r2)
        cutoff = min(2.0, max(0.9, cutoff))
        return dist <= cutoff


import signal
from contextlib import contextmanager

class TimeoutError(BaseException):
    pass

@contextmanager
def _timeout_context(seconds):
    if seconds is None or seconds <= 0:
        yield
        return

    def signal_handler(signum, frame):
        raise TimeoutError(f"Execution timed out after {seconds} seconds")

    old_handler = signal.signal(signal.SIGALRM, signal_handler)
    signal.alarm(int(seconds))
    try:
        yield
    finally:
        signal.alarm(0)
        signal.signal(signal.SIGALRM, old_handler)



def _get_formula(species):
    from collections import Counter
    c = Counter(species)
    return " ".join(f"{el}{c[el]}" for el in sorted(c))


# COF ONLY. Minimum number of HEAVY atoms a minimized COF fragment must remove
# from its normal counterpart to be worth keeping as a separate output; below
# this the minimized fragment is a near-duplicate and is discarded (after the
# node+one-linker fallback has also been tried).
#
# Heavy atoms only: a trim also adds a cap H at every new cut, so an
# all-atom count mixed skeleton removed with cuts made. Cap-only changes then
# switched the route (1043), and trims were judged by their H (1079: 8 heavy +
# 16 H passed a 20-atom bar; 245: 16 heavy removed but 8 cap H added, counted
# 8). The old bar was 20 atoms including H.
#
# Deliberately NOT applied to MOFs. Measured on the IRMOF series, 12 of 19
# structures clear a 20-atom bar by exactly one atom (reduction == 21), so any
# such threshold sits on a cliff edge there and would silently delete valid
# minimized fragments. MOF minimize output must stay untouched.
MIN_HEAVY_ATOM_REDUCTION_FOR_MINIMIZE_COF = 15


def _heavy_atom_count(species):
    return sum(1 for s in species if s != "H")


def _choose_cof_min(normal, first_ring, one_linker,
                    threshold=MIN_HEAVY_ATOM_REDUCTION_FOR_MINIMIZE_COF):
    """Pick the COF minimized fragment. `normal` and `first_ring` are
    extract() results (or None); `one_linker` is a zero-argument callable that
    builds the node + one linker variant, called only when the first-ring trim
    removes fewer than `threshold` heavy atoms. The variant removing more heavy
    atoms is kept if it reaches `threshold`.
    Returns (chosen result or None, heavy-atom reduction, route) with route
    "first_ring", "one_linker" or None."""
    if not normal or not first_ring:
        return None, -1, None
    n_heavy = _heavy_atom_count(normal.species)
    best, red, route = first_ring, n_heavy - _heavy_atom_count(first_ring.species), "first_ring"
    if red < threshold:
        alt = one_linker()
        if alt:
            alt_red = n_heavy - _heavy_atom_count(alt.species)
            if alt_red > red:
                best, red, route = alt, alt_red, "one_linker"
    if red >= threshold:
        return best, red, route
    return None, red, None


def _process_cof_file(args_tuple):
    cif_path, radius, center, layer_mode, timeout = args_tuple
    import os
    src_path = cif_path   # the user's file; cif_path may become a converted copy
    base = _strip_input_ext(os.path.basename(src_path))
    _sdf_dir = None
    try:
        if src_path.lower().endswith(".sdf"):
            import tempfile
            _sdf_dir = tempfile.mkdtemp(prefix="unifrag_sdf_")
            cif_path = _sdf_to_cif(src_path, _sdf_dir)
        with _timeout_context(timeout):
            frag = COFFragmenter(radius=radius, layer_mode=layer_mode)

            # Pre-scan the PARENT before fragmenting it. A model that is
            # already broken cannot produce a valid fragment, and the defect
            # is otherwise inherited by every fragment cut from it.
            try:
                from pymatgen.core import Structure as _PmgStructure
                _parent = _PmgStructure.from_file(cif_path)
                _defects = frag.prescan_parent(_parent)
            except Exception as _pre_err:
                print(f"[{base}] Pre-scan skipped: {_pre_err}")
                _defects = []
            if _defects:
                reason = "; ".join(f"{rule}: {detail}" for rule, detail in _defects)
                print(f"[{base}] PRE-SCAN REJECTED - {reason}")
                try:
                    import shutil
                    dest_dir = os.path.join(os.path.dirname(src_path),
                                            "prescan_quarantine")
                    os.makedirs(dest_dir, exist_ok=True)
                    shutil.move(src_path, os.path.join(dest_dir, os.path.basename(src_path)))
                    with open(os.path.join(dest_dir, "prescan_report.csv"), "a") as fh:
                        fh.write('"{}","{}","{}"\n'.format(
                            os.path.basename(src_path),
                            ";".join(rule for rule, _ in _defects),
                            reason.replace('"', "'")))
                except Exception as move_err:
                    print(f"[{base}] Failed to quarantine rejected file: {move_err}")
                return {
                    "cif": os.path.basename(src_path),
                    "norm_atoms": "PRESCAN", "norm_formula": "PRESCAN",
                    "min_atoms": "PRESCAN", "min_formula": "PRESCAN",
                    "norm_res": None, "min_res": None,
                    "only_linker_res": [],
                }

            # A parent drawn with bare sp3 carbons (CH2 without its two H) has
            # no closed-shell reading; complete them before fragmenting, from
            # a P1 copy so every path (coffragmentor reads the file itself)
            # sees the same parent. Nothing else of the parent changes.
            work_path = cif_path
            _repaired_parent = None
            _loaded = None
            try:
                try:
                    _loaded = Structure.from_file(cif_path, occupancy_tolerance=100.0)
                except Exception:
                    # extract()'s own fallback parser
                    _loaded = CifParser(cif_path, occupancy_tolerance=2.1).get_structures(primitive=False)[0]
                if _loaded.is_ordered:
                    _rep, _n_ch2 = frag.cof_repair_parent(_loaded)
                    if _n_ch2:
                        import tempfile
                        from pymatgen.io.cif import CifWriter
                        _tmp_dir = tempfile.mkdtemp(prefix="unifrag_ch2_")
                        work_path = os.path.join(_tmp_dir, os.path.basename(cif_path))
                        CifWriter(_rep).write_file(work_path)
                        _repaired_parent = _rep
                        print(f"[{base}] -> COF parent: added 2 H on {_n_ch2} bare sp3 C "
                              f"(CH2 drawn without H) before fragmenting.")
            except Exception as _rep_err:
                print(f"[{base}] Bare-CH2 check skipped: {_rep_err}")

            res = frag.extract(work_path, center_idx=center, output_path=None, minimize=False)
            norm_atoms = len(res.species) if res else 0
            norm_formula = _get_formula(res.species) if res else "N/A"
            # Snapshot right after the normal-mode call: extract() resets
            # extracted_linkers/extracted_nodes on every invocation, and for
            # some COF paths (e.g. Path A/B) they are only populated during
            # the normal (non-minimize) pass. Grabbing them now avoids losing
            # them to the reset at the top of the minimize-mode call below.
            extracted_linkers_snapshot = list(getattr(frag, "extracted_linkers", []) or [])
            extracted_nodes_snapshot = list(getattr(frag, "extracted_nodes", []) or [])
            partner_op_snapshot = getattr(frag, "partner_op", None)
            # Judge a block's stacked copy against the contact the assembled
            # fragment was accepted at, never tighter than the usual 2.4 A bar.
            _block_dimer_floor = min(
                2.4, float(getattr(frag, "_partner_contact", 2.4) or 2.4)
            )
            min_atoms = "N/A"
            min_formula = "N/A"
            res_min = None
            if res and len(res.species) > 50:
                print(f"[{base}] Normal size > 50. Auto-generating minimize version...")
                candidate_min = frag.extract(work_path, center_idx=center, output_path=None, minimize=True)

                def _one_linker_min():
                    # First-ring trimming cannot shrink this one enough (typical
                    # of large-node COFs whose linkers are already small). Retry
                    # keeping the node plus exactly one complete linker.
                    print(f"[{base}] Minimize removed fewer than "
                          f"{MIN_HEAVY_ATOM_REDUCTION_FOR_MINIMIZE_COF} heavy atoms; "
                          f"retrying with node + one linker...")
                    return frag.extract(work_path, center_idx=center, output_path=None,
                                        minimize=True, single_linker=True)

                res_min, reduction, _route = _choose_cof_min(res, candidate_min, _one_linker_min)
                if res_min:
                    min_atoms = len(res_min.species)
                    min_formula = _get_formula(res_min.species)
                elif candidate_min:
                    print(f"[{base}] Minimize removed only {reduction} heavy atoms "
                          f"(< {MIN_HEAVY_ATOM_REDUCTION_FOR_MINIMIZE_COF}); skipping minimized fragment.")
            only_linker_res = []
            if extracted_linkers_snapshot:
                for idx, (lsp, lco) in enumerate(extracted_linkers_snapshot):
                    if partner_op_snapshot is not None:
                        lsp_final, lco_final = COFFragmenter._dimerize_block(
                            partner_op_snapshot, lsp, lco,
                            label=f"{base}FragCofOnlyLinker", floor=_block_dimer_floor)
                    else:
                        lsp_final = list(lsp)
                        lco_final = [np.array(c) for c in lco]
                    lbl = f"{base}FragCofOnlyLinker{idx}" if len(extracted_linkers_snapshot) > 1 else f"{base}FragCofOnlyLinker"
                    try:
                        qm_linker = frag._make_cof_qm_ready(lsp_final, lco_final, label=lbl)
                        only_linker_res.append(qm_linker)
                    except Exception as e:
                        print(f"[{base}] Failed to generate QM-ready OnlyLinker fragment: {e}")

            only_node_res = []
            if extracted_nodes_snapshot:
                for idx, (nsp, nco) in enumerate(extracted_nodes_snapshot):
                    if partner_op_snapshot is not None:
                        nsp_final, nco_final = COFFragmenter._dimerize_block(
                            partner_op_snapshot, nsp, nco,
                            label=f"{base}FragCofOnlyNode", floor=_block_dimer_floor)
                    else:
                        nsp_final = list(nsp)
                        nco_final = [np.array(c) for c in nco]
                    lbl = f"{base}FragCofOnlyNode{idx}" if len(extracted_nodes_snapshot) > 1 else f"{base}FragCofOnlyNode"
                    try:
                        qm_node = frag._make_cof_qm_ready(nsp_final, nco_final, label=lbl)
                        only_node_res.append(qm_node)
                    except Exception as e:
                        print(f"[{base}] Failed to generate QM-ready OnlyNode fragment: {e}")

            # Judge every frame's closed-shell formal charge, and the parent's
            # own, here where the parent is at hand; the writer holds any frame
            # that is not formally neutral and tags parent_charge=.
            _pstruct = _repaired_parent if _repaired_parent is not None else _loaded
            try:
                _parent_q = frag.cof_parent_formal_charge(_pstruct) if _pstruct is not None else None
            except Exception:
                _parent_q = None
            for _r in [res, res_min] + only_linker_res + only_node_res:
                if _r is not None:
                    _r.parent_charge = _parent_q
                    try:
                        _r.formal_charge = frag.cof_formal_charge_of(_r.species, _r.coords)
                    except Exception as _fc_err:
                        print(f"[{base}] Formal-charge check failed: {_fc_err}")
                        _r.formal_charge = None

        return {
            "cif": os.path.basename(src_path),
            "norm_atoms": norm_atoms,
            "norm_formula": norm_formula,
            "min_atoms": min_atoms,
            "min_formula": min_formula,
            "norm_res": res,
            "min_res": res_min,
            "only_linker_res": only_linker_res,
            "only_node_res": only_node_res
        }
    except TimeoutError as e:
        print(f"[{base}] TimeoutError: {e}")
        try:
            import shutil
            dest_dir = os.path.join(os.path.dirname(src_path), "timed_out_structures")
            os.makedirs(dest_dir, exist_ok=True)
            shutil.move(src_path, os.path.join(dest_dir, os.path.basename(src_path)))
            print(f"[{base}] Moved timed-out file to {dest_dir}")
        except Exception as move_err:
            print(f"[{base}] Failed to move timed-out file: {move_err}")
        return {
            "cif": os.path.basename(src_path),
            "norm_atoms": "TIMEOUT", "norm_formula": "TIMEOUT",
            "min_atoms": "TIMEOUT", "min_formula": "TIMEOUT",
            "norm_res": None, "min_res": None,
            "only_linker_res": [],
            "only_node_res": []
        }
    except Exception as e:
        print(f"[{base}] Error: {e}")
        return {
            "cif": os.path.basename(src_path),
            "norm_atoms": "ERROR", "norm_formula": "ERROR",
            "min_atoms": "ERROR", "min_formula": "ERROR",
            "norm_res": None, "min_res": None,
            "only_linker_res": [],
            "only_node_res": []
        }
    finally:
        if _sdf_dir:
            import shutil
            shutil.rmtree(_sdf_dir, ignore_errors=True)
        _tmp = locals().get("_tmp_dir")
        if _tmp:
            import shutil
            shutil.rmtree(_tmp, ignore_errors=True)


def _process_bio_file(args_tuple):
    pdb_path, window_size, stride, use_pdbfixer, ph, chain, timeout = args_tuple
    import os
    base = os.path.basename(pdb_path)
    if base.lower().endswith(".pdb"):
        base = base[:-4]
    try:
        with _timeout_context(timeout):
            frag_pre = MacromolFragmenter()
            _defects = []
            try:
                _defects = frag_pre.prescan_parent(pdb_path)
            except Exception as _pre_err:
                print(f"[{base}] Pre-scan skipped: {_pre_err}")
            if _defects:
                reason = "; ".join(f"{rule}: {detail}" for rule, detail in _defects)
                print(f"[{base}] PRE-SCAN REJECTED - {reason}")
                try:
                    import shutil
                    dest_dir = os.path.join(os.path.dirname(pdb_path),
                                            "prescan_quarantine")
                    os.makedirs(dest_dir, exist_ok=True)
                    shutil.move(pdb_path, os.path.join(dest_dir, os.path.basename(pdb_path)))
                    with open(os.path.join(dest_dir, "prescan_report.csv"), "a") as fh:
                        fh.write('"{}","{}","{}"\n'.format(
                            os.path.basename(pdb_path),
                            ";".join(rule for rule, _ in _defects),
                            reason.replace('"', "'")))
                except Exception as move_err:
                    print(f"[{base}] Failed to quarantine rejected file: {move_err}")
                return {
                    "pdb": os.path.basename(pdb_path),
                    "n_windows": "PRESCAN", "total_atoms": "PRESCAN",
                    "results": [],
                }

            frag = MacromolFragmenter(
                window_size=window_size, stride=stride,
                use_pdbfixer=use_pdbfixer, ph=ph,
            )
            # Pass write_files=False to avoid saving individual window XYZs on disk
            results = frag.extract(pdb_path, output_dir=None, chain=chain, write_files=False)
            n_windows = len(results) if results else 0
            total_atoms = sum(len(r.species) for r in results) if results else 0
        return {
            "pdb": os.path.basename(pdb_path),
            "n_windows": n_windows,
            "total_atoms": total_atoms,
            "results": results or [],
        }
    except TimeoutError as e:
        print(f"[{base}] TimeoutError: {e}")
        try:
            import shutil
            dest_dir = os.path.join(os.path.dirname(pdb_path), "timed_out_structures")
            os.makedirs(dest_dir, exist_ok=True)
            shutil.move(pdb_path, os.path.join(dest_dir, os.path.basename(pdb_path)))
            print(f"[{base}] Moved timed-out file to {dest_dir}")
        except Exception as move_err:
            print(f"[{base}] Failed to move timed-out file: {move_err}")
        return {
            "pdb": os.path.basename(pdb_path),
            "n_windows": "TIMEOUT",
            "total_atoms": "TIMEOUT",
            "results": [],
        }
    except Exception as e:
        print(f"[{base}] Error: {e}")
        return {
            "pdb": os.path.basename(pdb_path),
            "n_windows": "ERROR",
            "total_atoms": "ERROR",
            "results": [],
        }


def _process_mof_file(args_tuple):
    cif_path, radius, center, nmetals, timeout = args_tuple
    import os
    src_path = cif_path   # the user's file; cif_path may become a converted copy
    base = _strip_input_ext(os.path.basename(src_path))
    _sdf_dir = None
    
    # Passing None to skip individual file saving in folder mode
    out_norm = None
    out_min = None
    
    try:
        if src_path.lower().endswith(".sdf"):
            import tempfile
            _sdf_dir = tempfile.mkdtemp(prefix="unifrag_sdf_")
            cif_path = _sdf_to_cif(src_path, _sdf_dir)
        with _timeout_context(timeout):
            frag = MOFFragmenter(radius=radius)

            # Pre-scan the PARENT before fragmenting it, same as the COF path.
            try:
                from pymatgen.core import Structure as _PmgStructure
                _parent = _PmgStructure.from_file(cif_path)
                _defects = frag.prescan_parent(_parent)
            except Exception as _pre_err:
                print(f"[{base}] Pre-scan skipped: {_pre_err}")
                _defects = []
            if _defects:
                reason = "; ".join(f"{rule}: {detail}" for rule, detail in _defects)
                print(f"[{base}] PRE-SCAN REJECTED - {reason}")
                try:
                    import shutil
                    dest_dir = os.path.join(os.path.dirname(src_path),
                                            "prescan_quarantine")
                    os.makedirs(dest_dir, exist_ok=True)
                    shutil.move(src_path, os.path.join(dest_dir, os.path.basename(src_path)))
                    with open(os.path.join(dest_dir, "prescan_report.csv"), "a") as fh:
                        fh.write('"{}","{}","{}"\n'.format(
                            os.path.basename(src_path),
                            ";".join(rule for rule, _ in _defects),
                            reason.replace('"', "'")))
                except Exception as move_err:
                    print(f"[{base}] Failed to quarantine rejected file: {move_err}")
                return {
                    "cif": os.path.basename(src_path),
                    "norm_atoms": "PRESCAN", "norm_formula": "PRESCAN",
                    "min_atoms": "PRESCAN", "min_formula": "PRESCAN",
                    "norm_res": None, "min_res": None,
                    "only_linker_res": [], "only_node_res": [],
                }

            res = frag.extract(cif_path, center_idx=center, nmetals=nmetals,
                               output_path=out_norm, minimize=False)
            # extract() resets extracted_linkers at its start, so the
            # minimize pass below would otherwise replace (or erase) the
            # linkers of the normal fragment. MECWEX lost its OnlyLinker this
            # way and a later duplicate (NIFSED) emitted a broken one instead.
            # Same snapshot as _process_cof_file.
            extracted_linkers_snapshot = list(getattr(frag, "extracted_linkers", []) or [])

            norm_atoms = len(res.species) if res else 0
            norm_formula = _get_formula(res.species) if res else "N/A"
            
            min_atoms = "N/A"
            min_formula = "N/A"
            res_min = None
            
            if res and len(res.species) > 50:
                print(f"[{base}] Normal size > 50. Auto-generating minimize version...")
                res_min = frag.extract(cif_path, center_idx=center, nmetals=nmetals,
                                       output_path=out_min, minimize=True)
                if res_min:
                    min_atoms = len(res_min.species)
                    min_formula = _get_formula(res_min.species)
            only_linker_res = []
            if extracted_linkers_snapshot:
                for idx, (lsp, lco) in enumerate(extracted_linkers_snapshot):
                    lbl = f"{base}FragMofOnlyLinker{idx}" if len(extracted_linkers_snapshot) > 1 else f"{base}FragMofOnlyLinker"
                    try:
                        qm_linker = frag._make_qm_ready_linker(lsp, lco, label=lbl)
                        only_linker_res.append(qm_linker)
                    except Exception as e:
                        print(f"[{base}] Failed to generate QM-ready OnlyLinker fragment: {e}")

            # Judge every fragment's closed-shell formal charge here, where the
            # parent (and so the metal oxidation states) is known; the writer
            # quarantines anything that is not 0.
            try:
                _parent_q = frag.parent_formal_charge()
            except Exception:
                _parent_q = None
            for _r in [res, res_min] + only_linker_res:
                if _r is not None:
                    _r.parent_charge = _parent_q
                    try:
                        _r.formal_charge = frag.formal_charge_of(_r.species, _r.coords)
                    except Exception as _fc_err:
                        print(f"[{base}] Formal-charge check failed: {_fc_err}")
                        _r.formal_charge = None

        return {
            "cif": os.path.basename(src_path),
            "norm_atoms": norm_atoms,
            "norm_formula": norm_formula,
            "min_atoms": min_atoms,
            "min_formula": min_formula,
            "norm_res": res,
            "min_res": res_min,
            "only_linker_res": only_linker_res
        }
    except TimeoutError as e:
        print(f"[{base}] TimeoutError: {e}")
        try:
            import shutil
            dest_dir = os.path.join(os.path.dirname(src_path), "timed_out_structures")
            os.makedirs(dest_dir, exist_ok=True)
            shutil.move(src_path, os.path.join(dest_dir, os.path.basename(src_path)))
            print(f"[{base}] Moved timed-out file to {dest_dir}")
        except Exception as move_err:
            print(f"[{base}] Failed to move timed-out file: {move_err}")
        return {
            "cif": os.path.basename(src_path),
            "norm_atoms": "TIMEOUT",
            "norm_formula": "TIMEOUT",
            "min_atoms": "TIMEOUT",
            "min_formula": "TIMEOUT",
            "norm_res": None,
            "min_res": None,
            "only_linker_res": []
        }
    except Exception as e:
        print(f"[{base}] Error: {e}")
        return {
            "cif": os.path.basename(src_path),
            "norm_atoms": "ERROR",
            "norm_formula": "ERROR",
            "min_atoms": "ERROR",
            "min_formula": "ERROR",
            "norm_res": None,
            "min_res": None,
            "only_linker_res": []
        }
    finally:
        if _sdf_dir:
            import shutil
            shutil.rmtree(_sdf_dir, ignore_errors=True)


def main():
    parser = argparse.ArgumentParser(
        description="OOP fragmenter core for MOF / COF / Bio-macromolecule"
    )
    parser.add_argument("input_path", help="CIF or SDF file (PDB for --kind bio), or a folder of them")
    parser.add_argument("--kind", choices=["mof", "cof", "bio"], default="mof")
    parser.add_argument("--nproc", type=int, default=1, help="Number of parallel processes for folder mode.")
    # MOF / COF shared
    parser.add_argument("--radius", type=float, default=6.0)
    parser.add_argument("--center", type=int, default=-1)
    parser.add_argument("--nmetals", type=int, default=3)
    parser.add_argument("--output", default="fragment.xyz")
    parser.add_argument("--minimize", action="store_true")
    parser.add_argument(
        "--cof-layer",
        choices=["auto", "monomer", "dimer"],
        default="auto",
        help="COF layer output mode for layered COFs.",
    )
    # Bio-specific
    parser.add_argument(
        "--window-size", type=int, default=5,
        help="Number of residues per sliding window (bio mode, default 5).",
    )
    parser.add_argument(
        "--stride", type=int, default=1,
        help="Residue step between consecutive windows (bio mode, default 1).",
    )
    parser.add_argument(
        "--output-dir", default=None,
        help="Output directory for bio-fragment XYZ files and summary CSV.",
    )
    parser.add_argument(
        "--chain", default=None,
        help="PDB chain ID to extract (bio mode). Default: largest chain.",
    )
    parser.add_argument(
        "--ph", type=float, default=7.0,
        help="pH for PDBFixer hydrogen placement (bio mode, default 7.0).",
    )
    parser.add_argument(
        "--no-pdbfixer", dest="no_pdbfixer", action="store_true",
        help="Skip PDBFixer pre-processing and use the PDB as-is (bio mode).",
    )
    parser.add_argument(
        "--overwrite", dest="overwrite", action="store_true",
        help="Overwrite previous runs and start from scratch in folder mode (disables auto-continue).",
    )
    parser.add_argument(
        "--timeout", type=float, default=300.0,
        help="Timeout in seconds for processing a single structure (default 300.0s / 5 min). Set to 0 to disable.",
    )
    args = parser.parse_args()

    if args.kind == "mof":
        import os
        import glob
        import multiprocessing
        
        is_dir = os.path.isdir(args.input_path)
        if is_dir:
            cif_files = _list_structure_files(args.input_path)
            out_dir = args.input_path
        else:
            if not os.path.exists(args.input_path):
                print(f"File not found: {args.input_path}")
                return
            cif_files = [args.input_path]
            out_dir = os.path.dirname(os.path.abspath(args.input_path))
            
        if not cif_files:
            print(f"No CIF or SDF files found to process.")
            return
            
        csv_path = os.path.join(out_dir, "fragmentation_summary.csv")
        extxyz_path = os.path.join(out_dir, "fragments_collection.extxyz")
        # Open-shell fragments the parity repair could not close are held here.
        quarantine_path = os.path.join(out_dir, "fragments_quarantine.extxyz")
        
        seen_keys = set()
        # Same key as the writer below, so a resumed run judges
        # duplicates exactly as a fresh one.
        _identity_key_fn = _collection_key
        if is_dir:
            if os.path.exists(csv_path) and not args.overwrite:
                # Load completed files from CSV
                completed_files = set()
                try:
                    with open(csv_path, "r") as f:
                        lines = f.readlines()
                    for line in lines[1:]:
                        if line.strip():
                            parts = line.split(",")
                            if parts:
                                completed_files.add(parts[0].strip())
                except Exception as e:
                    print(f"Warning: could not read existing summary CSV: {e}")
                
                # Load seen keys from existing extxyz
                if os.path.exists(extxyz_path):
                    seen_keys = _load_seen_keys_from_extxyz(extxyz_path, _identity_key_fn)
                
                # Filter out files that are already completed
                cif_files = [f for f in cif_files if os.path.basename(f) not in completed_files]
                print(f"Auto-resuming run. Found {len(completed_files)} already completed files. {len(cif_files)} files remaining.")
                print("To start from scratch instead, run with the --overwrite flag.")
            else:
                # Initialize files
                with open(csv_path, "w") as f:
                    f.write("cif_file,normal_atoms,normal_formula,norm_duplicate,min_atoms,min_formula,min_duplicate\n")
                if os.path.exists(extxyz_path):
                    os.remove(extxyz_path)
                # A fresh run must not append to an old run's quarantine.
                if os.path.exists(quarantine_path):
                    os.remove(quarantine_path)
        else:
            if os.path.exists(extxyz_path):
                seen_keys = _load_seen_keys_from_extxyz(
                    extxyz_path, _identity_key_fn,
                    exclude_base=_clean_base_of(args.input_path))
                
        pool_args = [(cif, args.radius, args.center, args.nmetals, args.timeout) for cif in cif_files]
        
        def _flush_mof_result(r, seen_keys, csv_path, extxyz_path, is_dir):
            norm_dup = "no"
            min_dup = "no"
            if r['norm_res']:
                ckey = _collection_key(r['norm_res'].species, r['norm_res'].coords)
                if ckey in seen_keys: norm_dup = "yes"
            if r['min_res']:
                ckey = _collection_key(r['min_res'].species, r['min_res'].coords)
                if ckey in seen_keys: min_dup = "yes"

            new_extxyz_frags = []
            for key in ["norm_res", "min_res"]:
                res_obj = r[key]
                if res_obj:
                    ckey = _collection_key(res_obj.species, res_obj.coords)
                    if ckey in seen_keys:
                        continue
                    seen_keys.add(ckey)
                    suffix = "Min" if key == "min_res" else ""
                    base_name = r["cif"]
                    base_name = _strip_input_ext(base_name)
                    clean_base = base_name.replace("[", "").replace("]", "").replace("_", "")
                    frag_name = f"{clean_base}FragMof{suffix}"
                    new_extxyz_frags.append((res_obj.species, res_obj.coords, frag_name,
                                             res_obj.capped_h, res_obj.formal_charge,
                                             res_obj.parent_charge))

            if r.get("only_linker_res"):
                for idx, res_obj in enumerate(r["only_linker_res"]):
                    ckey = _collection_key(res_obj.species, res_obj.coords)
                    if ckey in seen_keys:
                        continue
                    seen_keys.add(ckey)
                    base_name = r["cif"]
                    base_name = _strip_input_ext(base_name)
                    clean_base = base_name.replace("[", "").replace("]", "").replace("_", "")
                    # No "_" anywhere in a label: QM drivers key restart files on
                    # label.split("_")[0], so "X_0" and "X_1" would share one GBW.
                    suffix = f"{idx}" if len(r["only_linker_res"]) > 1 else ""
                    frag_name = f"{clean_base}FragMofOnlyLinker{suffix}"
                    new_extxyz_frags.append((res_obj.species, res_obj.coords, frag_name,
                                             res_obj.capped_h, res_obj.formal_charge,
                                             res_obj.parent_charge))

            csv_row = f"{r['cif']},{r['norm_atoms']},{r['norm_formula']},{norm_dup},{r['min_atoms']},{r['min_formula']},{min_dup}\n"

            # Every fragment must be closed-shell. One the parity repair could
            # not close (it printed "could not automatically fix odd electron
            # count") is held in the quarantine instead of the collection, as
            # in _flush_cof_result, judged with the repair's own count. Its key
            # is released so a later structure with the same skeleton can
            # still provide a closed-shell copy.
            # A fragment is written charge=0, so its closed-shell formal
            # charge (FragmentResult.formal_charge) must be 0 as well; one the
            # charge balance could not neutralise, or could not judge (None),
            # is held the same way.
            # parent_charge= marks a fragment of a parent that is not itself
            # charge-balanced (written only then; "unknown" = cannot judge).
            clean_frags, odd_frags = [], []
            for species, coords, frag_name, capped_h, fq, pq in new_extxyz_frags:
                ptag = "" if pq == 0 else f"parent_charge={'unknown' if pq is None else pq}"
                z = MOFFragmenter._parity_z_sum(species)
                if z % 2:
                    reason = f"quarantine=odd_electron zsum={z}"
                    why = f"odd electron count (Z_sum={z})"
                elif fq != 0:
                    reason = f"quarantine=charge formal_charge={fq}"
                    why = f"formal charge {fq}, not the written 0"
                else:
                    clean_frags.append((species, coords, frag_name, capped_h, ptag))
                    continue
                reason = f"{reason} {ptag}".strip()
                odd_frags.append((species, coords, frag_name, capped_h, reason))
                seen_keys.discard(
                    _collection_key(species, coords))
                print(f"  -> QUARANTINED '{frag_name}': {why}; held in "
                      f"fragments_quarantine.extxyz, not written to the main collection.")

            if is_dir:
                with open(csv_path, "a") as f:
                    f.write(csv_row)
                # capped_h records which atoms this code added, as for COF,
                # so QA can tell them from the crystal's own atoms.
                for species, coords, frag_name, capped_h, ptag in clean_frags:
                    _write_extxyz(extxyz_path, species, coords, frag_name,
                                  extra=ptag, capped_h=capped_h)
                for species, coords, frag_name, capped_h, reason in odd_frags:
                    _write_extxyz(quarantine_path, species, coords, frag_name,
                                  extra=reason, capped_h=capped_h)
            else:
                base_name = r["cif"]
                base_name = _strip_input_ext(base_name)
                clean_base = base_name.replace("[", "").replace("]", "").replace("_", "")
                
                _update_csv_rows(
                    csv_path, 
                    r["cif"], 
                    [csv_row], 
                    "cif_file,normal_atoms,normal_formula,norm_duplicate,min_atoms,min_formula,min_duplicate\n"
                )
                _update_extxyz_collection(extxyz_path, clean_base,
                                          [f[:4] for f in clean_frags])
                if odd_frags or os.path.exists(quarantine_path):
                    _update_extxyz_collection(
                        quarantine_path, clean_base,
                        [(sp, co, nm, ch) for sp, co, nm, ch, _z in odd_frags])

        if is_dir and args.nproc > 1:
            print(f"Processing {len(cif_files)} CIF files using {args.nproc} processes...")
            with multiprocessing.Pool(args.nproc) as pool:
                # imap, not imap_unordered: results are flushed in input order,
                # so which of two duplicate structures keeps a shared fragment
                # does not depend on which worker happens to finish first.
                for r in pool.imap(_process_mof_file, pool_args):
                    _flush_mof_result(r, seen_keys, csv_path, extxyz_path, is_dir=True)
        else:
            for pa in pool_args:
                _flush_mof_result(_process_mof_file(pa), seen_keys, csv_path, extxyz_path, is_dir=is_dir)
                
        print(f"Processing complete.")
        print(f"CSV summary updated at: {csv_path}")
        if os.path.exists(extxyz_path):
            print(f"ExtXYZ collection updated at: {extxyz_path}")

    elif args.kind == "cof":
        import os
        import glob
        import multiprocessing

        is_dir = os.path.isdir(args.input_path)
        if is_dir:
            cif_files = _list_structure_files(args.input_path)
            out_dir = args.input_path
        else:
            if not os.path.exists(args.input_path):
                print(f"File not found: {args.input_path}")
                return
            cif_files = [args.input_path]
            out_dir = os.path.dirname(os.path.abspath(args.input_path))

        if not cif_files:
            print(f"No CIF or SDF files found to process.")
            return

        csv_path = os.path.join(out_dir, "fragmentation_summary.csv")
        extxyz_path = os.path.join(out_dir, "fragments_collection.extxyz")
        # Open-shell fragments the parity repair could not close are held here.
        quarantine_path = os.path.join(out_dir, "fragments_quarantine.extxyz")
        # Fragments that survive the parity repair with an odd electron count are
        # open-shell and would need multiplicity != 1, so they never enter the
        # main collection; they are held there instead, labelled with why.
        
        seen_keys = set()
        _identity_key_fn = _collection_key
        if is_dir:
            if os.path.exists(csv_path) and not args.overwrite:
                # Load completed files from CSV
                completed_files = set()
                try:
                    with open(csv_path, "r") as f:
                        lines = f.readlines()
                    for line in lines[1:]:
                        if line.strip():
                            parts = line.split(",")
                            if parts:
                                completed_files.add(parts[0].strip())
                except Exception as e:
                    print(f"Warning: could not read existing summary CSV: {e}")
                
                # Load seen keys from existing extxyz
                if os.path.exists(extxyz_path):
                    seen_keys = _load_seen_keys_from_extxyz(extxyz_path, _identity_key_fn)
                
                # Filter out files that are already completed
                cif_files = [f for f in cif_files if os.path.basename(f) not in completed_files]
                print(f"Auto-resuming run. Found {len(completed_files)} already completed files. {len(cif_files)} files remaining.")
                print("To start from scratch instead, run with the --overwrite flag.")
            else:
                with open(csv_path, "w") as f:
                    f.write("cif_file,normal_atoms,normal_formula,norm_duplicate,min_atoms,min_formula,min_duplicate\n")
                if os.path.exists(extxyz_path):
                    os.remove(extxyz_path)
                # A fresh run must not append to an old run's quarantine.
                if os.path.exists(quarantine_path):
                    os.remove(quarantine_path)
        else:
            if os.path.exists(extxyz_path):
                seen_keys = _load_seen_keys_from_extxyz(
                    extxyz_path, _identity_key_fn,
                    exclude_base=_clean_base_of(args.input_path))

        pool_args = [(cif, args.radius, args.center, args.cof_layer, args.timeout) for cif in cif_files]

        def _flush_cof_result(r, seen_keys, csv_path, extxyz_path, is_dir):
            # Duplicate detection uses the H-aware, topology-aware collection
            # key (see _collection_key), as the MOF writer does.
            norm_dup = "no"
            min_dup = "no"
            if r['norm_res']:
                ckey = _collection_key(r['norm_res'].species, r['norm_res'].coords)
                if ckey in seen_keys: norm_dup = "yes"
            if r['min_res']:
                ckey = _collection_key(r['min_res'].species, r['min_res'].coords)
                if ckey in seen_keys: min_dup = "yes"

            new_extxyz_frags = []
            for key in ["norm_res", "min_res"]:
                res_obj = r[key]
                if res_obj:
                    ckey = _collection_key(res_obj.species, res_obj.coords)
                    if ckey in seen_keys:
                        continue
                    seen_keys.add(ckey)
                    suffix = "Min" if key == "min_res" else ""
                    base_name = r["cif"]
                    base_name = _strip_input_ext(base_name)
                    clean_base = base_name.replace("[", "").replace("]", "").replace("_", "")
                    frag_name = f"{clean_base}FragCof{suffix}"
                    new_extxyz_frags.append((res_obj.species, res_obj.coords, frag_name,
                                             res_obj.capped_h, res_obj.formal_charge,
                                             res_obj.parent_charge))

            if r.get("only_linker_res"):
                for idx, res_obj in enumerate(r["only_linker_res"]):
                    ckey = _collection_key(res_obj.species, res_obj.coords)
                    if ckey in seen_keys:
                        continue
                    seen_keys.add(ckey)
                    base_name = r["cif"]
                    base_name = _strip_input_ext(base_name)
                    clean_base = base_name.replace("[", "").replace("]", "").replace("_", "")
                    suffix = f"{idx}" if len(r["only_linker_res"]) > 1 else ""
                    frag_name = f"{clean_base}FragCofOnlyLinker{suffix}"
                    new_extxyz_frags.append((res_obj.species, res_obj.coords, frag_name,
                                             res_obj.capped_h, res_obj.formal_charge,
                                             res_obj.parent_charge))

            if r.get("only_node_res"):
                for idx, res_obj in enumerate(r["only_node_res"]):
                    ckey = _collection_key(res_obj.species, res_obj.coords)
                    if ckey in seen_keys:
                        continue
                    seen_keys.add(ckey)
                    base_name = r["cif"]
                    base_name = _strip_input_ext(base_name)
                    clean_base = base_name.replace("[", "").replace("]", "").replace("_", "")
                    suffix = f"{idx}" if len(r["only_node_res"]) > 1 else ""
                    frag_name = f"{clean_base}FragCofOnlyNode{suffix}"
                    new_extxyz_frags.append((res_obj.species, res_obj.coords, frag_name,
                                             res_obj.capped_h, res_obj.formal_charge,
                                             res_obj.parent_charge))

            csv_row = f"{r['cif']},{r['norm_atoms']},{r['norm_formula']},{norm_dup},{r['min_atoms']},{r['min_formula']},{min_dup}\n"

            # Every frame is written charge=0: it must be closed-shell and
            # formally neutral, or it is held in the quarantine (odd electron
            # count, or quarantine=charge). parent_charge= marks a frame
            # of a parent that is not itself neutral (see _cof_frame_verdict).
            clean_frags, odd_frags = [], []
            for species, coords, frag_name, capped_h, fq, pq in new_extxyz_frags:
                reason, ptag = _cof_frame_verdict(species, fq, pq)
                if reason:
                    odd_frags.append((species, coords, frag_name, capped_h, reason))
                else:
                    clean_frags.append((species, coords, frag_name, capped_h, ptag))
            for _sp, _co, frag_name, _ch, reason in odd_frags:
                print(f"  -> QUARANTINED '{frag_name}': {reason}; held in "
                      f"fragments_quarantine.extxyz, not written to the main collection.")
                # A fragment that is being held back must not keep its
                # duplicate key: it claimed the key above, before anyone knew
                # it was an open shell, and a later structure with the same
                # skeleton was then skipped as a duplicate of something the
                # collection never received. 1049's node vanished exactly that
                # way, suppressed by 1050's quarantined radical.
                seen_keys.discard(
                    _collection_key(_sp, _co))

            if is_dir:
                with open(csv_path, "a") as f:
                    f.write(csv_row)
                for species, coords, frag_name, capped_h, ptag in clean_frags:
                    _write_extxyz(extxyz_path, species, coords, frag_name,
                                  extra=ptag, capped_h=capped_h)
                for species, coords, frag_name, capped_h, reason in odd_frags:
                    _write_extxyz(quarantine_path, species, coords, frag_name,
                                  extra=reason, capped_h=capped_h)
            else:
                base_name = r["cif"]
                base_name = _strip_input_ext(base_name)
                clean_base = base_name.replace("[", "").replace("]", "").replace("_", "")
                
                _update_csv_rows(
                    csv_path, 
                    r["cif"], 
                    [csv_row], 
                    "cif_file,normal_atoms,normal_formula,norm_duplicate,min_atoms,min_formula,min_duplicate\n"
                )
                _update_extxyz_collection(
                    extxyz_path, clean_base,
                    [(sp, co, nm, ch) for sp, co, nm, ch, _t in clean_frags])
                if odd_frags:
                    _update_extxyz_collection(
                        quarantine_path, clean_base,
                        [(sp, co, nm, ch) for sp, co, nm, ch, _z in odd_frags],
                    )

        if is_dir and args.nproc > 1:
            print(f"Processing {len(cif_files)} CIF files using {args.nproc} processes...")
            with multiprocessing.Pool(args.nproc) as pool:
                # imap, not imap_unordered: results are flushed in input order,
                # so which of two duplicate structures keeps a shared fragment
                # does not depend on which worker happens to finish first.
                for r in pool.imap(_process_cof_file, pool_args):
                    _flush_cof_result(r, seen_keys, csv_path, extxyz_path, is_dir=True)
        else:
            for pa in pool_args:
                _flush_cof_result(_process_cof_file(pa), seen_keys, csv_path, extxyz_path, is_dir=is_dir)

        print(f"Processing complete.")
        print(f"CSV summary updated at: {csv_path}")
        if os.path.exists(extxyz_path):
            print(f"ExtXYZ collection updated at: {extxyz_path}")
        if os.path.exists(quarantine_path):
            n_q = len(_parse_extxyz(quarantine_path))
            print(f"QUARANTINE: {n_q} fragment(s) held at {quarantine_path} "
                  f"(odd electron count or formal charge not 0; excluded from the main collection).")

    else:  # bio
        import os
        import glob
        import multiprocessing

        is_dir = os.path.isdir(args.input_path)
        if is_dir:
            pdb_files = sorted(glob.glob(os.path.join(args.input_path, "*.pdb")),
                               key=_natural_sort_key)
            out_dir = args.input_path
        else:
            if not os.path.exists(args.input_path):
                print(f"File not found: {args.input_path}")
                return
            pdb_files = [args.input_path]
            out_dir = os.path.dirname(os.path.abspath(args.input_path))

        if not pdb_files:
            print(f"No PDB files found to process.")
            return

        csv_path = os.path.join(out_dir, "bio_fragmentation_summary.csv")
        extxyz_path = os.path.join(out_dir, "bio_fragments_collection.extxyz")
        
        seen_keys = set()
        _identity_key_fn = (
            COFFragmenter._chemical_identity_key
            if getattr(args, "kind", "mof") == "cof"
            else MOFFragmenter._chemical_identity_key
        )
        if is_dir:
            if os.path.exists(csv_path) and not args.overwrite:
                # Load completed files from CSV
                completed_files = set()
                try:
                    with open(csv_path, "r") as f:
                        lines = f.readlines()
                    for line in lines[1:]:
                        if line.strip():
                            parts = line.split(",")
                            if parts:
                                completed_files.add(parts[0].strip())
                except Exception as e:
                    print(f"Warning: could not read existing summary CSV: {e}")
                
                # Load seen keys from existing extxyz
                if os.path.exists(extxyz_path):
                    seen_keys = _load_seen_keys_from_extxyz(extxyz_path, _identity_key_fn)
                
                # Filter out files that are already completed
                pdb_files = [f for f in pdb_files if os.path.basename(f) not in completed_files]
                print(f"Auto-resuming run. Found {len(completed_files)} already completed files. {len(pdb_files)} files remaining.")
                print("To start from scratch instead, run with the --overwrite flag.")
            else:
                with open(csv_path, "w") as f:
                    f.write("pdb_file,window_name,n_atoms,is_duplicate\n")
                if os.path.exists(extxyz_path):
                    os.remove(extxyz_path)
        else:
            if os.path.exists(extxyz_path):
                seen_keys = _load_seen_keys_from_extxyz(
                    extxyz_path, exclude_base=_clean_base_of(args.input_path))

        pool_args = [
            (pdb, args.window_size, args.stride, not args.no_pdbfixer, args.ph, args.chain, args.timeout)
            for pdb in pdb_files
        ]

        def _flush_bio_result(r, seen_keys, csv_path, extxyz_path, is_dir):
            base_name = r["pdb"]
            if base_name.lower().endswith(".pdb"): base_name = base_name[:-4]
            clean_base = base_name.replace("[", "").replace("]", "").replace("_", "")
            
            rows_to_write = []
            new_extxyz_frags = []
            
            for win_idx, res_obj in enumerate(r["results"]):
                win_name = f"{clean_base}W{win_idx:03d}"
                ckey = MOFFragmenter._chemical_identity_key(res_obj.species, res_obj.coords)
                if ckey in seen_keys:
                    rows_to_write.append(f"{r['pdb']},{win_name},{len(res_obj.species)},yes\n")
                else:
                    seen_keys.add(ckey)
                    rows_to_write.append(f"{r['pdb']},{win_name},{len(res_obj.species)},no\n")
                    new_extxyz_frags.append((res_obj.species, res_obj.coords, win_name))

            if is_dir:
                with open(csv_path, "a") as f:
                    for row in rows_to_write:
                        f.write(row)
                for species, coords, win_name in new_extxyz_frags:
                    _write_extxyz(extxyz_path, species, coords, win_name)
            else:
                _update_csv_rows(
                    csv_path, 
                    r["pdb"], 
                    rows_to_write, 
                    "pdb_file,window_name,n_atoms,is_duplicate\n"
                )
                _update_extxyz_collection(extxyz_path, clean_base, new_extxyz_frags)

        if is_dir and args.nproc > 1:
            print(f"Processing {len(pdb_files)} PDB files using {args.nproc} processes...")
            with multiprocessing.Pool(args.nproc) as pool:
                # imap, not imap_unordered: results are flushed in input order,
                # so which of two duplicate structures keeps a shared fragment
                # does not depend on which worker happens to finish first.
                for r in pool.imap(_process_bio_file, pool_args):
                    _flush_bio_result(r, seen_keys, csv_path, extxyz_path, is_dir=True)
        else:
            for pa in pool_args:
                _flush_bio_result(_process_bio_file(pa), seen_keys, csv_path, extxyz_path, is_dir=is_dir)

        print(f"Processing complete.")
        print(f"CSV summary updated at: {csv_path}")
        if os.path.exists(extxyz_path):
            print(f"ExtXYZ collection updated at: {extxyz_path}")


if __name__ == "__main__":
    main()
