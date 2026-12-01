# Copyright (C) 2023-2026 Jure Cerar
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

"""
:mod:`flat.modelling`
=====================
Module for modelling molecular objects.
"""

from pymol import cmd, CmdException
import numpy as np
import collections
import io
from . import three_letter


@cmd.extend
def relax(selection, backbone=True, neighbors=True, cycles=1_000, state=0, *, _self=cmd):
    """
    DESCRIPTION
        Relax the given selection using sculpting wizard.
    USAGE
        relax selection [, backbone [, neighbors [, cycles [, state ]]]]
    ARGUMENTS
        selection : str
            Atom selection.
        backbone : bool, default = True
            Include backbone in sculpting (opposed to side-chains only).
        neighbors : bool, default = True
            Include atoms near (6 Angstroms) to selection in sculpting.
        cycles : int, default = 1000
            Number of sculpting cycles.
        state : int, default = 0
            Object state.
    """
    backbone, neighbors,  = int(backbone), int(neighbors)
    cycles, state = int(cycles), int(state)

    if not _self.get_object_list(selection):
        raise CmdException(f"Empty selection: {selection}")
    obj = _self.get_object_list(selection)[0]

    _self.protect()
    _self.deprotect(selection)
    if not backbone:
        _self.protect("name CA+C+N+O+OXT")
    if neighbors:
        _self.deprotect(f"byres ({obj} within 6.0 of ({selection}))")

    _self.sculpt_activate(obj, state)

    _self.set("sculpt_vdw_weight", 0.25, obj)  # Low VDW forces
    _self.set("sculpt_field_mask", 0x1FF, obj)  # Default
    _self.sculpt_iterate(obj, state, int(cycles * 0.75))

    _self.set("sculpt_field_mask", 0x01F, obj)  # Local Geometry Only
    _self.sculpt_iterate(obj, state, int(cycles * 0.25))

    _self.unset("sculpt_vdw_weight", obj)
    _self.unset("sculpt_field_mask", obj)
    _self.sculpt_deactivate(obj)
    _self.deprotect()


@cmd.extend
def mutate(selection, name, sculpt=0, cycles=100, *, _self=cmd):
    """
    DESCRIPTION
        Mutate a single residue and select best rotamer. Optionally
        fit lowest energy mutant rotamer to structure.
    USAGE
        mutate selection, name [, sculpt [, cycles ]]
    ARGUMENTS
        selection : string
            atom selection to renumber.
        name : str
            Name of fragment to insert. 
        sculpt : bool, default = False
            Sculpt inserted residue.
        cycles : int, default = 100
            Number of sculpting cycles.
    SEE ALSO
        :func:`replace`
    """    
    if len(_self.get_model(selection).get_residues()) != 1:
        raise CmdException("Multiple residues in selection.")
    if len(name) == 1:
        name = three_letter.get(name, name)

    try:
        _self.wizard("mutagenesis")
        _self.do("refresh_wizard")
        _self.get_wizard().set_mode(name.upper())
        _self.get_wizard().do_select(f"byres ({selection})")

        scores = _self.get_wizard().bump_scores
        if scores:
            frame = scores.index(min(scores)) + 1
        else:
            frame = 1
        _self.frame(str(frame))
        _self.get_wizard().apply()

    finally:
        _self.set_wizard()

    if int(sculpt):
        relax(selection, 1, 1, int(cycles))


@cmd.extend
def replace(selection, name, sculpt=True, cycles=100, *, quiet=1, _self=cmd):
    """
    DESCRIPTION
        Replace target residue with fragment. Use for ONLY for non-standard residues.
    USAGE
        insert selection, name [, sculpt [, cycles ]]
    ARGUMENTS
        selection : str
            Atom selection.
        name : str
            Name of fragment. 
        sculpt : bool, default = True
            Sculpt inserted residue.
        cycles : int, default = 100
            Number of sculpting cycles.
    SEE ALSO
        :func:`mutate`
    """
    try:
        from .creating import fragment
    except ImportError:
        from pymol import fragment

    sculpt, cycles = int(sculpt), int(cycles)
    name = str(name).upper()

    if len(_self.get_model(selection).get_residues()) != 1:
        raise CmdException("Multiple residues in selection.")

    sele_name = _self.get_unused_name("replace")
    _self.select(sele_name, selection)

    # Get prev and next residue
    prev_name = _self.get_unused_name("prev")
    _self.select(prev_name, f"(neighbor {selection}) & name C")
    next_name = _self.get_unused_name("next")
    _self.select(next_name, f"(neighbor {selection}) & name N")

    # Get carbonyl position
    _self.iterate_state(1, f"{selection} and name O",
                        "stored.list=[x,y,z]")

    try:
        # Create fragment
        frag_name = _self.get_unused_name("tmp")
        fragment(name, frag_name)

        # Copy properties to fragment
        model = _self.get_object_list(selection)[0]
        at = _self.get_model(selection).atom[0]
        segi, chain, resi = at.segi, at.chain, at.resi
        _self.alter(frag_name, f"segi,chain,resi='{segi}','{chain}',{resi}")

        # Align fragment to target
        if (_self.count_atoms(f"({sele_name} & name CB)") == 1 and
                _self.count_atoms(f"({frag_name} & name CB)") == 1):
            _self.pair_fit(
                f"({frag_name} & name CA)",
                f"({sele_name} & name CA)",
                f"({frag_name} & name CB)",
                f"({sele_name} & name CB)",
                f"({frag_name} & name C)",
                f"({sele_name} & name C)",
                f"({frag_name} & name N)",
                f"({sele_name} & name N)",
                quiet=quiet
            )
        else:
            _self.pair_fit(
                f"({frag_name} & name CA)",
                f"({sele_name} & name CA)",
                f"({frag_name} & name C)",
                f"({sele_name} & name C)",
                f"({frag_name} & name N)",
                f"({sele_name} & name N)",
                quiet=quiet
            )

        # Remove original residue and attach
        _self.remove(sele_name)
        _self.fuse(frag_name, model, mode=3)
        _self.edit()

        # now connect them
        new_res = f"/{model}/{segi}/{chain}/`{resi}"
        _self.bond(f"{new_res}/N", prev_name)
        _self.bond(f"{new_res}/C", next_name)
        _self.alter_state(1, f"{new_res}/O",
                          "(x,y,z)=stored.list")  # fix carbonyl
        _self.h_fix(new_res)

        if sculpt > 0:
            relax(new_res, 1, 1, cycles)

    finally:
        # Clean up
        _self.delete(prev_name)
        _self.delete(next_name)
        _self.delete(sele_name)
        _self.delete(frag_name)

    return


@cmd.extend
def add_missing_atoms(selection, sculpt=False, cycles=100, *, _self=cmd):
    """
    DESCRIPTION
        Mutate those residues to themselves which have missing atoms.
    USAGE
        add_missing_atoms selection [, sculpt [, cycles ]]
    ARGUMENTS
        selection : string
            Atom selection.
        sculpt : bool, default = False
            Sculpt inserted residue.
        cycles : int, default = 100
            Number of sculpting cycles.
    SOURCE
        From PSICO (c) 2010-2012 Thomas Holder, MPI for Developmental Biology
    """
    REFERENCE = {
        "ALA": {"CB"},
        "ARG": {"CB", "CG", "NE", "CZ", "NH1", "NH2", "CD"},
        "ASN": {"CB", "CG", "OD1", "ND2"},
        "ASP": {"CB", "CG", "OD1", "OD2"},
        "CYS": {"CB", "SG"},
        "GLN": {"CB", "CG", "CD", "NE2", "OE1"},
        "GLU": {"CB", "CG", "OE2", "CD", "OE1"},
        "GLY": set(),
        "HIS": {"CE1", "CB", "CG", "CD2", "ND1", "NE2"},
        "ILE": {"CB", "CD1", "CG1", "CG2"},
        "LEU": {"CB", "CG", "CD1", "CD2"},
        "LYS": {"CB", "CG", "NZ", "CE", "CD"},
        "MET": {"CB", "CG", "CE", "SD"},
        "PHE": {"CE1", "CB", "CG", "CZ", "CD1", "CD2", "CE2"},
        "PRO": {"CB", "CG", "CD"},
        "SER": {"OG", "CB"},
        "THR": {"CB", "OG1", "CG2"},
        "TRP": {"CZ2", "CB", "CG", "CH2", "CE3", "CD1", "CD2", "CZ3", "NE1", "CE2"},
        "TYR": {"CE1", "OH", "CB", "CG", "CZ", "CD1", "CD2", "CE2"},
        "VAL": {"CB", "CG1", "CG2"},
    }

    namelists = collections.defaultdict(list)
    _self.iterate(
        f"({selection}) & polymer",
        "namelists[model,segi,chain,resn,resi].append(name)",
        space=locals()
    )

    sele_list = []
    for key, namelist in namelists.items():
        resn = key[3]
        if resn not in REFERENCE:
            print(f"Error: Unknown residue: {resn!r}")
            continue

        if not REFERENCE[resn].issubset(namelist):
            try:
                _self.wizard("mutagenesis")
                _self.do("refresh_wizard")
                _self.get_wizard().set_mode(resn)
                sele = "/{}/{}/{}/{}`{}".format(*key)
                _self.get_wizard().do_select(sele)
                scores = _self.get_wizard().bump_scores
                if scores:
                    frame = scores.index(min(scores)) + 1
                else:
                    frame = 1
                _self.frame(str(frame))
                _self.get_wizard().apply()
                sele_list.append(sele)
                # if not quiet:
                #     print(f"Mutated: {sele}")

            except Exception as ex:
                print(f"Mutating {sele!r} failed: {ex}")

            finally:
                _self.set_wizard()

    if int(sculpt):
        for sele in sele_list:
            relax(sele, 0, 0, int(cycles))

    return 


@cmd.extend
def fix_h(selection="all", *, _self=cmd):
    """
    DESCRIPTION
        Adds hydrogens with correct names onto a molecule using OpenMM based on known templates.

        .. note::

            It's a kludge and may need some love and persuasion to work. This adds hydrogens
            based on template i.e. it will most likely only work for proteins, sugars, and 
            DNA/RNA. Also needs to have well defined C- and N-terminus.

    USAGE
        fix_h [ selection ]
    ARGUMENTS
        selection : str, optional
            Atom selection.
    """
    import openmm
    import openmm.app

    if _self.get_model(selection).nAtom == 0:
        raise CmdException("Empty selection")

    objects = _self.get_object_list(selection)
    if len(objects) != 1:
        raise CmdException("Multiple objects in selection")

    # Pass structure to OpenMM with no hydrogens
    molstr = _self.get_str("pdb", f"({selection}) and ! hydrogen", -1)
    with io.StringIO(molstr) as f:
        structure = openmm.app.PDBFile(f)

    # Use modeller to add hydrogens from template
    modeller = openmm.app.Modeller(structure.topology, structure.positions)
    modeller.addHydrogens()

    # Load structure back
    with io.StringIO() as f:
        openmm.app.PDBFile.writeFile(modeller.topology, modeller.positions, f)
        molstr = f.getvalue()

    # Replace original structure
    tmp = _self.get_unused_name("_tmp")
    try:
        _self.load_raw(molstr, "pdb", tmp, 0, zoom=0)
        _self.remove(selection)
        _self.copy_to(objects[0], tmp, "", zoom=0)
    finally:
        _self.delete(tmp)


@cmd.extend
def update_align(mobile, target, state=1, fix="none", *, quiet=1, _self=cmd):
    """
    DESCRIPTION
        Update (and optionally fix) coordinates based on sequence alignment.
    USAGE
        update_align mobile, target [, state [, fix ]]
    ARGUMENTS
        mobile, target : str
            Atom selection of mobile and target.
        state : int, default = 1
            Select state
        fix : str, default = 'none'
            Method for fixing updated atoms: `restrain`, `fix`, `protect`, `none`. 
    SOURCE
        From PSICO (c) 2010-2012 Thomas Holder, MPI for Developmental Biology
    """
    aln = _self.get_unused_name("aln_hom")
    _self.align(mobile, target, object=aln, cycles=0, max_gap=-1)
    try:
        mobile_aln = f"({mobile}) & {aln}"
        _self.update(mobile_aln,
                     f"({target}) & {aln}",
                     state,
                     state,
                     matchmaker=0,
                     quiet=quiet)
        if fix == "restrain":
            _self.reference("store", mobile_aln, state, quiet=quiet)
            _self.flag("restrain", mobile_aln, "set", quiet=quiet)
        elif fix == "fix":
            _self.flag("fix", mobile_aln, "set", quiet=quiet)
        elif fix == "protect":
            _self.protect(mobile_aln, quiet=quiet)
        elif fix != "none":
            raise ValueError(fix)
    finally:
        _self.delete(aln)


@cmd.extend
def sculpt_homolog(mobile, target, state=1, cycles=1_000, fix="restrain", *, quiet=1, _self=cmd):
    """
    DESCRIPTION
        Sculpt mobile towards target, based on sequence alignment.
    USAGE 
        sculpt_homolog mobile, target [, state [, cycles [, fix ]]]
    ARGUMENTS
        mobile, target : str
            Atom selection of mobile and target.
        state : int, default = 1
            Select state
        cycles : int, default = 1000
            Number of sculpt iterations.
        fix : str, default = 'restrain'
            Method for fixing updated atoms: `restrain`, `fix`, `protect`, `none`.
    SOURCE
        From PSICO(c) 2010-2012 Thomas Holder, MPI for Developmental Biology
    """
    (mobile_object, ) = _self.get_object_list(mobile)
    _self.sculpt_activate(mobile_object, state)
    update_align(mobile, target, state, fix=fix, quiet=quiet, _self=_self)
    _self.sculpt_iterate(mobile, state, cycles)


@cmd.extend
def sbond(atom1="(pk1)", atom2="(pk2)", length=2.0, mode="center", state=1, cycles=1_000, *, _self=cmd):
    """
    DESCRIPTION
        Bond two selected atoms and relax the structure. Use the `PkAt` mouse action
        (typically, :kbd:`Ctrl` + :kbd:`middle-click`).

        Bond lengths:
            C-H 1.09   O-H 0.96   N-H 1.02   S-H 1.34
            C-C 1.53   C-O 1.42   C-N 1.46   C-S 1.82
            C=C 1.34   C=O 1.21   C=N 1.21   S-S 2.05
 
    USAGE 
        sbond [ atom1 [, atom2 [, length [, mode [, state, [, cycles ]]]]]]
    ARGUMENTS
        atom1, atom2 : str, default = '(pk1)', '(pk2)'
            Atom selection to bond.
        length : float, default = 2.0
            Bond length in Angstroms.
        mode : str, default = 'center'
            Bonding mode: `center` (bond is centered between atoms)
            or `reference` (bond is created from pk1 or pk2).
        state : int, default = 1
            Selected state.
        cycles : int, default = 1000
            Number of sculpt iterations.   
    """
    length = float(length)
    mode = str(mode)
    # Get atoms positions
    xyz1 = _self.get_coords(atom1, state)
    xyz2 = _self.get_coords(atom2, state)
    if xyz1.size != 3 or xyz2.size != 3:
        raise CmdException("Invalid selection")
    # Calculate new coordinates
    if mode.lower() == "center":
        vec = (xyz2 - xyz1)
        vec /= np.linalg.norm(vec)
        center = (xyz1 + xyz2) / 2
        new_xyz1 = center - length / 2 * vec
        new_xyz2 = center + length / 2 * vec
    elif mode.lower() == "reference":
        vec = (xyz2 - xyz1)
        vec /= np.linalg.norm(vec)
        new_xyz1 = xyz1
        new_xyz2 = xyz1 + length * vec
    else:
        raise CmdException(f"Invalid mode: {mode!r}")  
    # Update coordinates and minimize object with sculpting
    (object, ) = _self.get_object_list(f"{atom1}|{atom2}")
    _self.sculpt_activate(object, state)
    _self.load_coords(new_xyz1, atom1, state)
    _self.load_coords(new_xyz2, atom2, state)
    _self.flag("fix", f"{atom1} or {atom2}", "set")
    _self.sculpt_iterate(object, state, cycles)
    _self.flag("fix", f"{atom1} or {atom2}", "clear")
    # Form a bond between selection
    # NOTE: This must be the last step otherwise procedure will not work
    _self.bond(atom1, atom2)
    _self.edit(atom1, atom2)


# Autocomplete
cmd.auto_arg[0].update({
    "mutate": cmd.auto_arg[0]["zoom"],
    "relax": cmd.auto_arg[0]["zoom"],
    "mutate": cmd.auto_arg[0]["zoom"],
    "replace": cmd.auto_arg[0]["zoom"],
    "add_missing_atoms": cmd.auto_arg[0]["zoom"],
    "fix_h": cmd.auto_arg[0]["zoom"],
    "update_align": cmd.auto_arg[0]["align"],
    "sculpt_homolog": cmd.auto_arg[0]["align"],
    "sbond": cmd.auto_arg[0]["zoom"],
})
cmd.auto_arg[1].update({
    "mutate": [cmd.Shortcut(three_letter.values()), "residue", ""],
    "replace": [cmd.Shortcut(three_letter.values()), "residue", ""],
    "update_align": cmd.auto_arg[1]["align"],
    "sculpt_homolog": cmd.auto_arg[1]["align"],
    "sbond": cmd.auto_arg[0]["zoom"],
})

