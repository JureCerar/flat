# Copyright (C) 2023-2024 Jure Cerar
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
:mod:`flat.querying`
====================
Module for querying data from molecular objects.
"""

from pymol import cmd, CmdException
import numpy as np


@cmd.extend
def count(selection="all", *, _self=cmd):
    """
    DESCRIPTION
        Count number of atoms, residues, and mass in selection.
    USAGE
        count [ selection ]
    ARGUMENTS
        selection : str, optional
            Atom selection.
    """
    # Get model
    model = _self.get_model(f"({selection})")
    if not model.atom:
        raise CmdException("Empty selection!")
    # Get chains, residues, atoms, and mass
    mass = model.get_mass()
    n_chains = len(_self.get_chains(selection))
    n_residues = len(model.get_residues())
    n_atoms = model.nAtom
    # Print out info
    print(f"Chain(s): {n_chains}")
    print(f"Residue(s): {n_residues}")
    print(f"Atom(s): {n_atoms}")
    if mass < 1e3:
        print(f"Mass: {mass:.3f} Da")
    elif mass < 1e6:
        print(f"Mass: {mass/1e3:.3f} kDa")
    else:
        print(f"Mass: {mass/1e6:.3f} MDa")
    return (n_chains, n_residues, n_atoms, mass)


@cmd.extend
def length(selection="all", num=10, *, _self=cmd):
    """
    DESCRIPTION
        Return the chain, residue, and atoms lengths in selection.
    USAGE
        length [ selection [, num ]]
    ARGUMENTS
        selection : str, optional
            Atom selection.
        num : int, default = 10
            Number of list items to display.
    """
    num = int(num)
    if len(_self.get_object_list(selection)) > 1:
        raise CmdException("Multiple object in selection.")
    model = _self.get_model(selection)

    def truncate(lst, n):
        """ Return truncated list for writing """
        if n >= len(lst):
            string = str(lst)
        elif n < 1:
            string = str(lst)
        elif n == 1:
            string = str(lst[:1])[:-1]
            string += ", ... ]"
        else:
            lower = int(n // 2)
            upper = len(lst) + lower - n
            string = str(lst[:lower])[:-1]
            string += ", ... "
            string += str(lst[upper:])[1:]
        return string

    # Chains
    chains = _self.get_chains(selection)
    print("Chains:", len(chains), truncate(chains, num))
    # Residues
    residues = [int(model.atom[i].resi) for i in range(model.nAtom)]
    residues = list(dict.fromkeys(residues))
    print("Residues:", len(residues), truncate(residues, num))
    # Atoms
    atoms = [model.atom[i].index for i in range(model.nAtom)]
    atoms = list(dict.fromkeys(atoms))
    print("Atoms:", len(atoms), truncate(atoms, num))


@cmd.extend
def get_sasa(selection="polymer", state=0, dot_density=4, *, quiet=1, _self=cmd):
    """
    DESCRIPTION
        Get solvent accessible surface area for selection.
    USAGE
        get_sasa selection [, state [, dot_density ]]
    ARGUMENTS
        selection : str, optional
            Atom selection.
        state : int, default = 0
            Object state (0 for all states).
        dot_density : int, default = 4
            Sampling density (1-4). Higher density (more dots) means higher
            accuracy but slower performance. 
    RETURNS
        : float
            Solvent accessible surface area in square Angstroms.
    SEE ALSO
        get_area, get_sasa_relative
    """
    state, dot_density, quiet = int(state), int(dot_density), int(quiet)
    if state < 1:
        state = _self.get_state()
    tmp = _self.get_unused_name("_tmp")
    _self.create(tmp, selection, state, 1, zoom=0, quiet=1)
    _self.set("dot_solvent", 1, tmp)
    if dot_density > -1:
        _self.set("dot_density", dot_density, tmp)
    sasa = _self.get_area(tmp, quiet=quiet)
    _self.delete(tmp)
    return sasa


@cmd.extend
def iterate_to_list(selection, expression, *, space=None, _self=cmd):
    """
    DESCRIPTION
        Capture "iterate" results in a list.
    USAGE
        iterate_to_list selection, expression
    ARGUMENTS
        selection : str
            Atom selection.
        expression : str
            Property or list of properties in valid PyMOL syntax.
        space : Dict(), optional
            Namespace dictionary. Defaults to PyMOL namespace.
    RETURNS
        : List
            List of specified properties for selection.
    """
    outlist = []
    _self.iterate(
        selection,
        "outlist.append(({}))".format(expression),
        space=dict(space or (), outlist=outlist),
    )
    return outlist


@cmd.extend
def iterate_state_to_list(state, selection, expression, *, space=None, _self=cmd):
    """
    DESCRIPTION
        Capture "iterate_state" results in a list.
    USAGE
        iterate_state_to_list state, selection, expression
    ARGUMENTS
        state : int
            Object state.
        selection : str
            Atom selection.
        expression : str
            Property or list of properties in valid PyMOL syntax.
        space : Dict(), optional
            Namespace dictionary. Defaults to PyMOL namespace.
    RETURNS
        : List
            List of specified properties for selection.
    """
    outlist = []
    _self.iterate_state(
        state,
        selection,
        "outlist.append(({}))".format(expression),
        space=dict(space or (), outlist=outlist),
    )
    return outlist


@cmd.extend
def ext_coef(selection="all", state=-1, *, quiet=0, _self=cmd):
    """
    DESCRIPTION
        Calculate extinction coefficient and absorbance for native and folded protein.
        Extinction coefficients are in units of M^-1 cm^-1, at 280 nm measured in water.
    USAGE
        ext_coef [ selection [, state ]]
    ARGUMENTS
        selection : str, optional
            Atom selection.
        state : int, default = -1
            Object state (-1 for current state).
    RETURNS
        coef, abs : float
            Extinction coefficients and absorbance for native protein.
        coef0, abs0 : float
            Extinction coefficients and absorbance for denatured protein.
    REFERENCE
        * C.N. Pace, et. al, Protein Sci., 1995, doi:10.1002/pro.5560041120
        * H. Edelhoch, Biochemistry, 1967, doi:10.1021/bi00859a010
        * C.G. Gill & P.H. von Hippel, Anal. Biochem., 1989, doi:10.1016/0003-2697(89)90602-7
    """
    state = int(state) 
    nW = _self.count_atoms(f"({selection}) & resn TRP & guide", state=state)
    nY = _self.count_atoms(f"({selection}) & resn TYR & guide", state=state)
    nS = _self.count_atoms(f"({selection}) & resn CYS+CYS2 & guide", state=state)
    nSS = _self.count_atoms(f"({selection}) & (CYS+CYS2/SG and bound_to CYS+CYS2/SG)", state=state)
    # If not higher structure data is avaliable (i.e. calculating from fasta)
    nSS = nS if nSS == 0 else nSS
    # Calculate extinction coefficeint and absorbance at 1 mg/ml for native protein
    mass = _self.get_model(selection).get_mass()
    coef = nW * 5500 + nY * 1490 + nSS * 62.5
    abs = coef / mass
    coef0 = nW * 5500 + nY * 1490
    abs0 = coef0 / mass
    if not int(quiet):
        print("Extinction coefficients are in units of M^-1 cm^-1, at 280 nm measured in water.")
        print("")
        print(f"Ext. coefficient: {coef:.0f}")
        print(f"Abs 0.1% (=1 mg/mL): {abs:.3f}, for native protein.")
        print("")
        print(f"Ext. coefficient: {coef0:.0f}")
        print(f"Abs 0.1% (=1 mg/mL): {abs0:.3f}, for denatured protein.")

    return ((coef, abs), (coef0, abs0))


@cmd.extend
def get_seq(selection, chainbreak="/", unknown="?", quiet=1, *, _self=cmd):
    """
    DESCRIPTION
        Gets the one-letter sequence, including residues without coordinates.
    USAGE
        get_seq selection [, chainbreak [, unknown ]]
    ARGUMENTS
        selection : str
            Atom selection.
        chainbreak : str, default = '/'
            Symbol to mark chain breaks.
        unknown : str, default = '?'
            Symbol for unknown residues.
    RETURNS
        : str
            One-letter sequence of selection.
    SOURCE
        From PSICO (c) 2010-2012 Thomas Holder, MPI for Developmental Biology
    """
    # See: https://github.com/speleo3/pymol-psico/blob/master/psico/modelling.py#L427
    from . import one_letter

    seq_list = []
    _self.iterate(
        f"({selection}) & polymer",
        "seq_list.append((resn, resv))",
        space=locals(),
    )

    def seqbuilder():
        prev_resv = None
        for resn, resv in seq_list:
            if resv != prev_resv:
                if prev_resv is not None and resv != prev_resv + 1:
                    yield chainbreak
                if resn in one_letter:
                    yield one_letter[resn]
                else:
                    print(f"Warning: Unknown residue {resn!r}")
                    yield unknown
                prev_resv = resv
    
    seq = seqbuilder()

    if not int(quiet):
        print("get_seq:", "".join(seq))

    return "".join(seq)


@cmd.extend
def get_ss(selection="all", chainbreak="/", unknown="?",  *, quiet=1, _self=cmd):
    """
    DESCRIPTION
        Get secondary structure of selection as string.
    USAGE
        get_ss [ selection [, chainbreak [, unknown ]]]
    ARGUMENTS
        selection : str, optional
            Atom selection.
        chainbreak : str, default = '/'
            Symbol to mark chain breaks.
        unknown : str, default = '?'
            Symbol for unknown structure element.
    """
    res_list = []
    _self.iterate(
        f"bca. ({selection})",
        "res_list.append((resv, ss))",
        space=locals()
    )

    seq = list()
    prev_resv = None
    for resv, ss in res_list:
        if resv != prev_resv:
            if prev_resv is not None and resv != prev_resv + 1:
                seq.append(chainbreak)
            if ss in ["S", "H"]:
                seq.append(ss)
            else:
                seq.append(unknown)
            prev_resv = resv

    if not int(quiet):
        print("get_ss:", "".join(seq))

    return "".join(seq)


@cmd.extend
def get_dipole(selection="all", state=0, var="formal_charge", vis=1, quiet=1, *, _self=cmd):
    """
    DESCRIPTION
        Get electric dipole momentum for atoms in selection. For `var` use
        either `partial_charge` or `formal_charge`. 
    USAGE
        get_dipole [ selection [, state [, var [, vis ]]]]
    ARGUMENTS
        selection : str, optional
            Atom selection.
        state : int
            Object state (0 for current state).
        var : str, default = 'formal_charge'
            Property used for calculation: `partial_charge` or `formal_charge`
        vis : int, default = True
            Visualize output.
    RETURNS
        : ndarray
            Dipole moment vector of size (3,) in Debyes.
    """
    from pymol import cgo
    state, vis, quiet = int(state), int(vis), int(quiet)

    bfact = []
    _self.iterate_state(state, selection, f"bfact.append({var})", space=locals())
    com = np.array(_self.centerofmass(selection, state))
    xyz = np.array(_self.get_coords(selection, state))
    bfact = np.array(bfact, dtype=float)

    if not any(bfact) or len(bfact) == 0:
       raise CmdException(f"Property '{var}' not assigned?")

    dipole = np.zeros(3)
    for i in range(len(xyz)):
        dipole += bfact[i] * (xyz[i] - com)

    dipole /= 0.2081943  # From [e*nm] to [D]

    if not quiet:
        print(
            " Util: Dipole_moment =",
            f"{np.linalg.norm(dipole):.3f} D",
            np.array2string(dipole, precision=2)
        )

    if vis:
        color1 = _self.get_color_tuple("red")
        color2 = _self.get_color_tuple("blue")

        # Scale arrow shape
        radius = 0.5
        hlength = radius * 3.0
        hradius = hlength * 0.6

        vmin, vmax = _self.get_extent(selection, state)
        norm = np.linalg.norm(np.array(vmax) - np.array(vmin))
        v = dipole / np.linalg.norm(dipole) * norm / 2

        xyz1 = com - v
        xyz2 = com + v
        xyz3 = xyz2 + v / np.linalg.norm(v) * hlength

        name = _self.get_unused_name("dipole")
        obj = [
            cgo.CYLINDER, *xyz1, *xyz2, radius, *color1, *color2,
            cgo.CONE, *xyz2, *xyz3, hradius, 0.0, *color2, *color2, 1.0, 0.0,
        ]
        _self.load_cgo(obj, name, state=state, zoom=1)

    return dipole


@cmd.extend
def density(selection="all", state=0, *, quiet=1, _self=cmd):
    """
    DESCRIPTION
        Calculate density of current state. Useful for simulations.
    USAGE
       density [ selection [, state ]]
    ARGUMENTS
        selection : str, optional
            Atom selection {default: all}
        state : int, default = 0
            Object state (0 for current state).
    RETURNS
        : float
            Density in :math:`kg/m^3`.
    """
    if not state:
        state = _self.get_state()

    model = _self.get_model(selection, state)
    symmetry = _self.get_symmetry(selection, state)

    if not symmetry:
        raise ValueError("No symmetry defined")

    volume = np.array(symmetry[0:3]).prod()
    mass = model.get_mass()
    density = mass / volume / 6.022 * 10 ** 4 

    if not quiet:
        print(f"Util: density = {density:.3f} kg/m^3")

    return density


@cmd.extend
def rgyro(selection="all", state=0, vis=True, *, quiet=1, _self=cmd):
    """
    DESCRIPTION
        Calculate radius of gyration for selection.
    USAGE
        rgyro [ selection [, state [, vis ]]]
    ARGUMENTS
        selection : str, optional
            Atom selection.
        state : int, default = 0
            Object state (0 for current state).
        vis : bool, default = True
            Visualize output.
    RETURNS
        : ndarray
            Radius of gyration vector of size (3,) in Angstroms.
    """
    state, vis, quiet = int(state), int(vis), int(quiet)

    model = _self.get_model(selection, state).atom
    xyz = np.array([i.coord for i in model])
    mass = np.array([i.get_mass() for i in model])
    com = _self.centerofmass(selection, state)

    r2 = np.sum((xyz - com) ** 2, axis=1)
    rog = np.sqrt(np.sum(mass * r2) / np.sum(mass))

    if not int(quiet):
        print(
            " Util: radius_of_gyration =",
            np.array2string(rog, precision=3), "Å"
        )

    if vis:
        object = "rog"
        _self.pseudoatom(object, pos=com, state=state, vdw=rog)
        _self.show("spheres", object)
        _self.set("sphere_transparency", 0.5, object)

    return rog


@cmd.extend
def get_longest_distance(selection="(all)", vis=True, *, _self=cmd):
    """
    DESCRIPTION
        Get longest distance in a selection.
    USAGE
        get_longest_distance [ selection [, vis ]]
    ARGUMENTS
        selection : str, optional
            Atom selection.
        vis : bool, default = True
            Visualize output.
    RETURNS
        : ndarray
            Distance vector of size (3,) in Angstroms.
    """
    from scipy import spatial

    xyz = np.array(_self.get_coords(selection, 1))

    # Find 2 points with largest distance (Convex Hull)
    xyz_hull = xyz[spatial.ConvexHull(xyz).vertices]
    dist_mat = spatial.distance_matrix(xyz_hull, xyz_hull)
    i, j = np.unravel_index(dist_mat.argmax(), dist_mat.shape)
    longest = xyz_hull[i] - xyz_hull[j]

    if vis:
        point_a = _self.get_unused_name("_point_A")
        point_b = _self.get_unused_name("_point_B")
        _self.pseudoatom(point_a, pos=xyz_hull[i].tolist())
        _self.pseudoatom(point_b, pos=xyz_hull[j].tolist())
        _self.distance(
            _self.get_unused_name("distance"),
            point_a,
            point_b,
            mode=0,
        )
        _self.delete(point_a)
        _self.delete(point_b)

    return longest


@cmd.extend
def get_raw_distances(names='', state=0, selection='all', quiet=1, *, _self=cmd):
    """
    DESCRIPTION
        Get the list of pair items from distance objects. Each list item is a
        tuple of (index1, index2, distance).
        Based on a script from Takanori Nakane, posted on pymol-users mailing list:
        http://www.mail-archive.com/pymol-users@lists.sourceforge.net/msg10143.html
    USAGE
        get_raw_distances [ names [, state [, selection ]]]
    ARGUMENTS
        names : str, optional
            Names of distance objects (no wildcards!). Defaults to all measurement objects.
        state : int
            Object state (0 for current state).
        selection : str, default = 'all'
            Atom selection.
    RETURNS
        : List
            A list of pair items from distance objects. Each list item is a
            tuple of indices pair and distance in Angstroms.
    SEE ALSO  
        select_distances, cmd.find_pairs, cmd.get_raw_alignment
    """
    from pymol.chempy import cpv

    state = int(state)
    if state < 1:
        state = _self.get_state()

    valid_names = _self.get_names_of_type("object:measurement")
    if names == "":
        names = " ".join(valid_names)
    else:
        for name in names.split():
            if name not in valid_names:
                raise CmdException(f"No such distance object: {name!r}")

    raw_objects = _self.get_session(names, 1, 1, 0, 0)["names"]

    xyz2idx = {}
    _self.iterate_state(
        state,
        selection,
        "xyz2idx[x,y,z] = (model,index)",
        space=locals()
    )

    r = []
    for obj in raw_objects:
        try:
            points = obj[5][2][state - 1][1]
            if points is None:
                raise ValueError
        except (IndexError, KeyError, ValueError):
            continue
        for i in range(0, len(points), 6):
            xyz1 = tuple(points[i:i + 3])
            xyz2 = tuple(points[i + 3:i + 6])
            try:
                r.append(
                    (
                        xyz2idx[xyz1],
                        xyz2idx[xyz2],
                        cpv.distance(xyz1, xyz2)
                    )
                )
                if not int(quiet):
                    print(f" get_raw_distances: {str(r[-1])}")
            except KeyError:
                if int(quiet) < 0:
                    print(f"Debug: no index for: {xyz1}, {xyz2}")
    return r


@cmd.extend
def get_contacts(selection1, selection2, name="contacts", state=0, 
                 hb_cutoff=3.6, sb_cutoff=4.0, pi_cutoff=4.8, *, _self=cmd):
    """
    DESCRIPTION
        Returns the average number of each contacts between two selections (the good, the bad,
        and the ugly): hydrogen bonds, salt bridges, pi-cation, and pi-pi interactions.
    USAGE
        get_contacts selection1, selection2 [ name [, cutoff [, state ]]]
    ARGUMENTS
        selection1, selection2 : str
            Atom selections.
        name : str, default = 'contacts'
            Name of output group.
        state : int, default = 0
            Object state (0 for all states).
        hb_cutoff : float, default = 3.6
            Cutoff distance for hydrogen bonds in Angstroms.
        sb_cutoff : float, default = 4.0
            Cutoff distance for salt bridges in Angstroms.
        pi_cutoff : float, default = 3.6
            Cutoff distance for pi-cation and pi-pi interactions in Angstroms.
    RETURNS
        : List[float]
            Average number of each type of interactions: hydrogen bonds, 
            salt bridges, pi-cation, and pi-pi.
    SEE ALSO
        :func:`get_raw_distances`, :func:`prolif`
    """
    state = int(state)

    # Check for empty selections
    if not _self.get_object_list(selection1):
        raise CmdException(f"Empty selection: {selection1!r}")
    if not _self.get_object_list(selection2):
        raise CmdException(f"Empty selection: {selection2!r}")

    # Generate new empty group
    name = _self.get_legal_name(name)
    _self.delete(name)
    _self.group(name)

    def get_aromatic(selection, name):
        """ Generate aromatic centers as pseudo-atoms """
        residues = []
        _self.iterate(
            f"({selection}) & (bca. resn PHE+TYR+TRP)",
            "residues.append((chain,resn,resi))",
            space=locals()
        )
        for chain, resn, resi in residues:
            selection = f"///{chain}/{resn}`{resi}/"
            if resn == "PHE":
                selection += "CG+CZ"
            elif resn == "TYR":
                selection += "CG+CZ"
            elif resn == "TRP":
                selection += "CE*+CZ*"
            _self.pseudoatom(name, selection)
        return


    try:
        # Get aromatic pseudo-atoms for each selections
        get_aromatic(selection1, "aromatic1")
        get_aromatic(selection2, "aromatic2")

        # ----------------------
        # hydrogen bonds
        _self.distance(
            "hbond",
            f"{selection1} & (donor|acceptor)",
            f"{selection2} & (donor|acceptor)",
            cutoff=hb_cutoff,
            mode=2,
            state=state,
        )
        num_hb = len(get_raw_distances("hbond", state))
        _self.set("dash_color", "yellow", "hbond")
        _self.group(name, "hbond")

        # ----------------------
        # salt bridges
        _self.distance(
            "salt_bridge",
            f"{selection1} & (fc. < 0 | fc. > 0)",
            f"{selection2} & (fc. < 0 | fc. > 0)",
            cutoff=sb_cutoff,
            mode=0,
            state=state,
        )
        num_sb = len(get_raw_distances("salt_bridge", state))
        _self.set("dash_color", "red", "salt_bridge")
        _self.group(name, "salt_bridge")

        # ----------------------
        # pi-cation bonds
        _self.distance(
            f"pi-cation",
            f"{selection1} & fc. > 0",
            "?aromatic2",
            cutoff=pi_cutoff,
            mode=0,
            state=state,
        )
        _self.distance(
            f"pi-cation",
            "?aromatic1",
            f"{selection2} & fc. > 0",
            cutoff=pi_cutoff,
            mode=0,
            state=state,
        )
        num_pi_cat = len(get_raw_distances("pi-cation", state))
        _self.set("dash_color", "purple", "pi-cation")
        _self.group(name, "pi-cation")

        # ----------------------
        # pi-pi bonds
        _self.distance(
            "pi-pi",
            "?aromatic1",
            "?aromatic2",
            cutoff=pi_cutoff,
            mode=0,
            state=state,
        )
        num_pi_pi = len(get_raw_distances("pi-pi", state))
        _self.set("dash_color", "gray", "pi-pi")
        _self.group(name, "pi-pi")

    finally:
        _self.delete("aromatic1")
        _self.delete("aromatic2")

    # Normalize to number of frames
    result = [num_hb, num_sb, num_pi_cat, num_pi_pi]
    if not state:
        num_states = _self.count_states()
        result = [r / num_states for r in result]

    return result


# Autocomplete
cmd.auto_arg[0].update({
    "count": cmd.auto_arg[0]["zoom"],
    "length": cmd.auto_arg[0]["zoom"],
    "get_sasa": cmd.auto_arg[0]["zoom"],
    "iterate_to_list": cmd.auto_arg[0]["zoom"],
    "ext_coef": cmd.auto_arg[0]["zoom"],
    "get_seq": cmd.auto_arg[0]["zoom"],
    "get_ss": cmd.auto_arg[0]["zoom"],
    "get_dipole": cmd.auto_arg[0]["zoom"],
    "density": cmd.auto_arg[0]["zoom"],
    "rgyro": cmd.auto_arg[0]["zoom"],
    "get_longest_distance": cmd.auto_arg[0]["zoom"],
    "get_contacts": cmd.auto_arg[0]["zoom"],
})
cmd.auto_arg[1].update({
    "iterate_to_list": cmd.auto_arg[0]["spectrum"],
    "iterate_state_to_list": cmd.auto_arg[0]["zoom"],
    "get_contacts": cmd.auto_arg[0]["zoom"],
})
cmd.auto_arg[2].update({
    "iterate_state_to_list": cmd.auto_arg[0]["spectrum"],
})
