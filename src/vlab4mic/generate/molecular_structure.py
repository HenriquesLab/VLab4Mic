import numpy as np
import yaml
import copy
import os
from Bio.PDB import PDBParser, MMCIFParser, PPBuilder, CaPPBuilder
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import matplotlib.pyplot as plt
import random

from ..utils.transform import cif_builder  # Verified
from ..utils.visualisation.matplotlib_plots import (
    draw1nomral_segment,
    add_ax_scatter,
    draw_nomral_segments,
)  # verified

from .labels import Label

from ..utils.data_format.visualisation import (
    format_coordinates,
    set_colorplot,
)  # verified

from ..utils.data_format.structural_format import builder_format  # verified

from ..utils.transform.normals import (  # verified
    normals_by_scaling,
    normals_by_local_plane,
    global_normal_direction,
)
from ..utils.sample import arrays


class MolecularStructureParser:
    def __init__(self):
        """
        Initialize a MolecularStructureParser object with default attributes.
        """
        self.id = ""
        self.chain_builder = "CaPPBuilder"
        self.ch_builder_max_dist = 5
        self.ppgen = None
        self.CIFdictionary = None
        # CIF fields read by the structure parser, reused by
        # generate_MMCIF_dictionary to avoid reading the file twice
        self._parsed_mmcif_dict = None
        self.protein_names = None
        self.assembly_operations = None
        self.chains_dict = None
        self.assembly_refpt = None
        self.assembly_atoms = None
        self.num_assembly_atoms = None
        self.store_atoms_assembly = True
        self.assymetric_defined = None
        self.label_targets = dict()
        self.label_normals = None
        # label_targets is a dictionary containing coordinates and parameters
        # for each labelling used. Keys are the name of the label
        self.plotting_params = dict()
        self.scale = 1e-10  # in meters
        self.axis = dict(pivot=None, direction=None)
        self.normals_params = {}
        self.normals_params["mode"] = "scaling"
        self.normals_params["normal_vector"] = None

    def _clear_labels(self):
        """
        Clear all label targets and normals, and the plotting parameters
        except those of the assembly atoms.
        """
        #print("labels cleared")
        self.label_targets = dict()
        self.label_normals = None
        temp_ = self.plotting_params["assemblyatoms"]
        self.plotting_params = dict()
        self.plotting_params["assemblyatoms"] = temp_

    def initialise_parsers(self, dictionary: dict):
        """
        Create molecular structure of the PDB/CIF based on its format and associated parameters.

        Parameters
        ----------
        dictionary : dict
            Dictionary with "file" (path), "ID", "format" ("PDB" or
            "CIF") and optionally "title".
        """
        print("Parsing structure. This might take a few seconds...")
        self.source_file = dictionary["file"]
        self.id = dictionary["ID"]
        self.format = dictionary["format"]
        try:
            self.identifier = dictionary["title"]
        except:
            self.identifier = ""
        if self.format == "PDB":
            parser = PDBParser()
            self.struct = parser.get_structure(self.identifier, self.source_file)
        elif self.format == "CIF":
            parser = MMCIFParser()
            self.struct = parser.get_structure(self.identifier, self.source_file)
            # MMCIFParser keeps the fields it read from the file (private
            # attribute); if absent, the file is read again when needed
            self._parsed_mmcif_dict = getattr(parser, "_mmcif_dict", None)
        else:
            print(f"{self.format} is not a valid format. Valid options are PDB or CIF.")
        if self.chain_builder == "PPBuilder":
            self.ppgen = PPBuilder(self.ch_builder_max_dist)
        elif self.chain_builder == "CaPPBuilder":
            self.ppgen = CaPPBuilder(self.ch_builder_max_dist)

    def __str__(self):
        return f"Structure object for {self.identifier} of {self.format} format"

    # BUILD STRUCTURE
    def build_structure(self):
        """
        Build the structure by generating chains, assembly operations, and
        reference point (each only if not yet generated).
        """
        print(f"Building structure for: {self.id}: {self.identifier}...")
        if self.chains_dict is None:
            self.generate_chains_sequences()
        if self.assembly_operations is None:
            self.generate_assemmbly_operations()
        if self.assembly_refpt is None:
            self.generate_assembly_reference_point()

    def generate_MMCIF_dictionary(self):
        """
        Generate a dictionary with all fields parsed from the CIF file.

        Reuses the fields read by the structure parser when available, then
        builds the protein names (see _gen_protein_names).
        """
        # generate the dictionary with all field parsed from CIF file,
        # reusing the one read by the structure parser when available
        parsed = getattr(self, "_parsed_mmcif_dict", None)
        if isinstance(parsed, dict):
            self.CIFdictionary = parsed
        else:
            self.CIFdictionary = MMCIF2Dict(self.source_file)
        self._parsed_mmcif_dict = None
        self._gen_protein_names()

    def get_atoms_infile(self):
        """
        Obtain all atom coordinates written in the PDB/CIF file (all models).

        Returns
        -------
        numpy.ndarray
            Array of atom coordinates (N, 3), in Å.
        """
        coordinates = []
        for chains in self.struct:
            for chain in chains:
                for residue in chain:
                    for atom in residue:
                        coordinates.append(atom.get_vector().get_array())
        # get array is a method for the class vector of biopython.
        # np.array(atom.get_vector()) does not return the coordinates from the vector
        return np.array(coordinates)

    def generate_chains_sequences(self):
        """
        Construct a dictionary with chain IDs as keys and peptide sequences as values.

        Sequences are the peptide fragments of each chain, joined (gaps
        between fragments are not marked).
        """
        seq_chains_dict = {}
        for chains in self.struct:
            for chain in chains:
                pps = self.ppgen.build_peptides(chain)
                sequence = ""
                for peptide in pps:
                    sequence += peptide.get_sequence()
                seq_chains_dict[chain.get_id()] = str(sequence)
        self.chains_dict = seq_chains_dict
        # nchains = len(list(seq_chains_dict.keys()))
        # print(f"file contains {nchains} chains")
    
    def _gen_protein_names(self):
        """
        Map each entity description (protein name) to its entity number
        and strand (chain) IDs.
        """
        protein_name = dict()
        try:
            chain_name = self.CIFdictionary["_entity.pdbx_description"]
        except:
            chain_name = None
        try:
            chain_number = self.CIFdictionary["_entity.id"]
        except:
            chain_number = None
        try:
            strand_id = self.CIFdictionary["_entity_poly.pdbx_strand_id"]
        except:
            strand_id = [None] * len(chain_name)
        if chain_name is not None and chain_number is not None:
            for  name, number, strands in zip(chain_name, chain_number, strand_id):
                protein_name[name] = {"number": number, "strand_id": strands}
        self.protein_names = protein_name
    
    def list_protein_names(self):
        """
        List all protein names in the structure.

        Returns
        -------
        list of str
            List of protein names (empty if none were parsed).
        """
        if self.protein_names is not None:
            if len(list(self.protein_names.keys())) > 0:
                return list(self.protein_names.keys())
        else:
            return []

    def _random_substring(string, size=5):
        """
        Generate a random substring of a given size from a string.

        Parameters
        ----------
        string : str
            Input string.
        size : int, optional
            Length of the substring. Default is 5.

        Returns
        -------
        str or None
            Random substring, or None if string is not longer than size.
        """
        if len(string) > size:
            # numpy random state, so motif choice follows the experiment seed
            start = int(np.random.randint(0, len(string) - size))
            end = start + size
            return string[start:end]

    def _sequence_substring(self, string, size=5, position="random"):
        """
        Extract a substring from a sequence at a specified position.

        Parameters
        ----------
        string : str
            Input sequence.
        size : int, optional
            Length of the substring. Default is 5.
        position : str, optional
            Position to extract from ("random", "cterminal", "nterminal").
            Default is "random". "cterminal" takes the size residues before
            the last one (the last residue is excluded).

        Returns
        -------
        str or None
            Extracted substring, or None for an unknown position.
        """
        if position == "random":
            return self._random_substring(string, size)
        elif position == "cterminal":
            start = len(string) - (size + 1)
            return string[start:(len(string)-1)]
        elif position == "nterminal":
            end = size 
            return string[0:end]

    def get_peptide_motif(self, chain_name=None, chain_id=None, size = 5, position="cterminal"):
        """
        Get a peptide motif from a specified chain and position.

        Chain name and chain ID not given are drawn at random (numpy global
        random state).

        Parameters
        ----------
        chain_name : str, optional
            Protein name, as in list_protein_names.
        chain_id : str, optional
            Chain ID. Default is a random strand of chain_name.
        size : int, optional
            Length of the motif. Default is 5.
        position : str, optional
            Position in the chain ("cterminal", "nterminal", "random").
            Default is "cterminal".

        Returns
        -------
        tuple
            (chain_name, chain_id, position, motif)
        """
        if chain_name is None:
            chains_in_structure = list(self.protein_names.keys())
            chain_name = chains_in_structure[np.random.randint(len(chains_in_structure))]
        if chain_id is None:
            try:
                strands = self.protein_names[chain_name]["strand_id"].split(",")
                chain_id = strands[np.random.randint(len(strands))]
            except:
                chain_ids = list(self.chains_dict.keys())
                chain_id = chain_ids[np.random.randint(len(chain_ids))]
        chain_sequence = self.chains_dict[chain_id]
        return chain_name, chain_id, position, self._sequence_substring(chain_sequence, size=size, position=position)

    def generate_assemmbly_operations(self):
        """
        Parse the rotation/translation operations needed to construct a molecular assembly from an asymmetric unit.

        Sets assembly_operations (operation ID to [rotation matrix,
        translation vector]) and assymetric_defined (True if there is more
        than one operation). PDB files and CIF files without operations are
        used as written.
        """
        if self.format == "PDB":
            print("Assembly operations are only defined for CIF format files.")
            self.assymetric_defined = False
        else:
            if self.CIFdictionary is None:  # check if already created
                self.generate_MMCIF_dictionary()
            if "_database_2.database_id" in self.CIFdictionary.keys():
                if "AlphaFoldDB" in self.CIFdictionary["_database_2.database_id"]:
                    self.assymetric_defined = False
            try:
                # get to know how many transformations there are
                transformation_ids = self.CIFdictionary["_pdbx_struct_oper_list.id"]
                # each element of the list is pair of matrix-vector needed to transform data
                # iterate over each of the transformations
                assembly_transformations = []
                for tr in range(len(transformation_ids)):
                    row1 = [
                        self.CIFdictionary["_pdbx_struct_oper_list.matrix[1][1]"][tr],
                        self.CIFdictionary["_pdbx_struct_oper_list.matrix[1][2]"][tr],
                        self.CIFdictionary["_pdbx_struct_oper_list.matrix[1][3]"][tr],
                    ]

                    row2 = [
                        self.CIFdictionary["_pdbx_struct_oper_list.matrix[2][1]"][tr],
                        self.CIFdictionary["_pdbx_struct_oper_list.matrix[2][2]"][tr],
                        self.CIFdictionary["_pdbx_struct_oper_list.matrix[2][3]"][tr],
                    ]

                    row3 = [
                        self.CIFdictionary["_pdbx_struct_oper_list.matrix[3][1]"][tr],
                        self.CIFdictionary["_pdbx_struct_oper_list.matrix[3][2]"][tr],
                        self.CIFdictionary["_pdbx_struct_oper_list.matrix[3][3]"][tr],
                    ]
                    rotation_matrix = np.array([row1, row2, row3], dtype="float")

                    vector = np.array(
                        [
                            self.CIFdictionary["_pdbx_struct_oper_list.vector[1]"][tr],
                            self.CIFdictionary["_pdbx_struct_oper_list.vector[2]"][tr],
                            self.CIFdictionary["_pdbx_struct_oper_list.vector[3]"][tr],
                        ],
                        dtype="float",
                    )
                    assembly_transformations.append([rotation_matrix, vector])
                struct_oper_dictionary = dict(zip(transformation_ids, assembly_transformations))
                if len(transformation_ids) > 1:
                    self.assymetric_defined = True
                        # print(
                        #    "This model is defined with more than one symmetric transformation.
                        # Will consider the assembly as assymetric defined"
                        # )
                else:
                    # when no assembly unit exist, there is only 1 transform expected
                    self.assymetric_defined = False
                    # print("This model is defined with only one symmetric transformation")
                self.assembly_operations = struct_oper_dictionary
            except:
                self.assymetric_defined = False
                

    def generate_assembly_reference_point(self):
        """
        Generate a reference point for the whole structure by constructing a full assembly and averaging all atom coordinates.

        Also sets the structure axis: from the assembly operations if the
        assembly is built from them (see _central_axis_from_rotations),
        otherwise [0, 0, 1]. If store_atoms_assembly is True, the assembly
        atoms are kept in assembly_atoms.
        """
        # this function could use a small portion of the atoms defined only
        allatoms_defined = self.get_atoms_infile()  # Parse all atoms in file
        self.atoms_in_file = allatoms_defined
        if self.assembly_operations is None:
            self.generate_assemmbly_operations()
        if self.assymetric_defined:
            # print(
            #    "Strcture is defined by assymetric units.
            # Generating symmetry partners with the following transformations."
            # )
            # hardcoded: use only transforms with integers as id
            assemblyatoms = cif_builder.sym_transforms_numeric_only(
                self.assembly_operations, allatoms_defined, show_transforms_used=False
            )
            assembly_reference_point = np.mean(assemblyatoms, axis=0)
            if self.store_atoms_assembly:
                # print("Storing assembly atoms")
                self.assembly_refpt = assembly_reference_point
                self.assembly_atoms = assemblyatoms
                self.num_assembly_atoms = np.shape(assemblyatoms)[0]
                assembly_plotting_params = dict(
                    plotsize=20, plotalpha=0.01, plotmarker="o", plotcolour="#000000"
                )
                self.plotting_params["assemblyatoms"] = assembly_plotting_params
            else:
                self.assembly_refpt = assembly_reference_point
            # define axis
            # print("Defining axis from rotations")
            vect = self._central_axis_from_rotations()
            self.set_axis_with_vector(vect)
            self.axis_reset = copy.copy(self.axis)
        else:
            # print(
            #    "Strcture is not defined by assymetric units. Using only atoms in file"
            # )
            if self.store_atoms_assembly:
                # print("Storing assembly atoms")
                self.assembly_refpt = np.mean(allatoms_defined, axis=0)
                assembly_plotting_params = dict(
                    plotsize=20, plotalpha=0.01, plotmarker="o", plotcolour="#000000"
                )
                self.assembly_atoms = allatoms_defined
                self.num_assembly_atoms = np.shape(allatoms_defined)[0]
                self.plotting_params["assemblyatoms"] = assembly_plotting_params
            else:
                self.assembly_refpt = np.mean(allatoms_defined, axis=0)
            self.set_axis_with_vector()  # default [0,0,1]
            self.axis_reset = copy.copy(self.axis)

    def _get_assemblyatoms(self):
        return self.assembly_atoms["coordinates"]

    def set_axis_from_point(self, axis_defining_point):
        """
        Set the axis of the structure using a point.

        Parameters
        ----------
        axis_defining_point : numpy.ndarray
            Point to define the axis direction.
        """
        direction = axis_defining_point - self.assembly_refpt
        self.axis = dict(pivot=self.assembly_refpt, direction=direction)

    # central axis definition

    def set_axis_with_vector(self, vector: np.array = np.array([0, 0, 1])):
        """
        Set the axis of the structure using a direction vector.

        Parameters
        ----------
        vector : numpy.ndarray, optional
            Direction vector. Default is [0, 0, 1].
        """
        self.axis = dict(pivot=self.assembly_refpt, direction=vector)

    def _central_axis_from_rotations(self):
        """
        Calculate the central axis orientation from the assembly operations.

        The axis is the eigenvector with eigenvalue 1 of the product of the
        rotation matrices of every operation but the first. If the
        eigenvectors are complex, [0, 0, 1] is returned.

        Returns
        -------
        numpy.ndarray
            Central axis vector.
        """
        average = np.identity(3)
        keys = list(self.assembly_operations.keys())
        for i in range(1, len(self.assembly_operations)):
            average = np.matmul(average, self.assembly_operations[keys[i]][0])
        eigenvalues, eigenvectors = np.linalg.eig(average)
        central_axis = eigenvectors[
            :, np.argmax(np.isclose(eigenvalues, 1.0))
        ]  # central axis is the eigenvector that corresponds to the eigenvalue = 1
        if central_axis.dtype == "complex128":
            central_axis = np.array([0, 0, 1])
        return central_axis

    # Parsing atoms

    def _get_atom_res_chain(self, chainnames: list, resnames: list, atomnames: list):
        """
        Parse the structure and return atom coordinates defined by atom name, residue ID, and chain ID.

        Parameters
        ----------
        chainnames : list of str
            List of chain IDs.
        resnames : list of str
            List of residue names.
        atomnames : list of str
            List of atom names.

        Returns
        -------
        numpy.ndarray
            Array of atom coordinates.
        """
        myatoms = []
        for model in self.struct:
            for chain in model:
                if chain.id in chainnames:
                    for residue in chain:
                        # this conditional checks if the residue is
                        # defined in resname list
                        if residue.resname.strip() in resnames:
                            for atom in residue:
                                if atom.name.strip() in atomnames:
                                    myatoms.append(atom.get_coord())
        return np.array(myatoms)

    def _get_site_specific(
        self, chainnames: list, resnames: list, atomnames: list, position: int
    ):
        """
        Parse the structure and return atom coordinates for a specific site.

        Parameters
        ----------
        chainnames : list of str
            List of chain IDs.
        resnames : list of str
            List of residue names.
        atomnames : list of str
            List of atom names.
        position : int
            Residue number (author numbering in the file).

        Returns
        -------
        numpy.ndarray
            Array of atom coordinates for the specific site.
        """
        print(f"looking in: {chainnames}, {resnames}, {atomnames}, {position}")
        myatoms = []
        for model in self.struct:
            for chain in model:
                if chain.id in chainnames:
                    for residue in chain:
                        #pos = pos + 1
                        pos = residue.id[1]
                        # this conditional checks if the residue is
                        # defined in resname list
                        print(
                            f"resname {pos}: {residue.get_resname()}, "
                        )
                        if residue.resname.strip() in resnames and position == pos:
                            for atom in residue:
                                if atom.name.strip() in atomnames:
                                    myatoms.append(atom.get_coord())
                                    print(
                                        f"site speficic found: {pos}, "
                                        f"{residue.resname.strip()}, "
                                        f"{atom.name.strip()} "
                                    )
        print(np.array(myatoms))
        return np.array(myatoms)

    def get_atom_res_chains_assembly(
        self, residues: list, atoms: list, position: int = None, chains: list[str]=None,
    ):
        """
        Parse the structure and return atom coordinates for specified residues and atoms, including assembly partners if defined.

        Parameters
        ----------
        residues : list of str
            List of residue names.
        atoms : list of str
            List of atom names.
        position : int, optional
            Residue number. Default is None (any position).
        chains : list of str, optional
            Chain IDs to search. Default is None (all chains).

        Returns
        -------
        numpy.ndarray
            Array of atom coordinates.
        """
        if self.chains_dict is None:
            self.generate_chains_sequences()  # Initialized as none
        if self.assembly_refpt is None:
            self.generate_assembly_reference_point()  # Initialized as none
        if self.assembly_operations is None:
            self.generate_assemmbly_operations()
        if chains is None:
            list_of_chains = list(self.chains_dict.keys())
        else:
            list_of_chains = chains
        # chains in structure on which to look for
        # print(f"Using chains {list_of_chains}")
        if position is None:
            atom_res_chain = self._get_atom_res_chain(list_of_chains, residues, atoms)
        else:
            atom_res_chain = self._get_site_specific(
                list_of_chains, residues, atoms, position
            )
        # atom_res_chain only considers a single asymmetric unit
        # if the CIF defines an assembly, the symmetry partners
        # of atom_res_chain are generated as well
        if self.assymetric_defined:
            # print("Generating symmetry partners for atoms parsed")
            atom_res_chain_assembly = cif_builder.sym_transforms_numeric_only(
                self.assembly_operations, atom_res_chain, show_transforms_used=False
            )
            return atom_res_chain_assembly
        else:
            return atom_res_chain

    def gen_targets_by_atoms(self,
                             label_name = "atoms", 
                             residues = None,
                             atoms = None,
                             position = None,
                             chains = None,
                             **kwargs):
        """
        Generate target sites from atoms of given residues (one site per atom).

        Parameters
        ----------
        label_name : str, optional
            Name for the label. Default is "atoms".
        residues : list of str, optional
            List of residue names.
        atoms : list of str, optional
            List of atom names.
        position : int, optional
            Residue number. Default is None (any position).
        chains : list of str, optional
            Chain IDs to search. Default is None (all chains).
        **kwargs
            Optional fluorophore and labeling_efficiency, stored with the
            target.
        """
        try:
            fluorophore = kwargs["fluorophore"]
        except:
            fluorophore = None
        try:
            labeling_efficiency = kwargs["labeling_efficiency"]
        except:
            labeling_efficiency = None
        colour = set_colorplot(self.plotting_params)
        parsed = self.get_atom_res_chains_assembly(
            residues,
            atoms,
            position,
            chains
        )
        self.label_targets[label_name] = self._wrapup_label_dictionary(
            parsed, labeling_efficiency, fluorophore
        )
        label_plotting_params = dict(
            plotsize=20, plotalpha=1, plotmarker="o", plotcolour=colour
        )
        self.plotting_params[label_name] = label_plotting_params

    # Parsing sequences

    def gen_targets_by_sequence(self, target_name, sequence, **kwargs):
        """
        Generate target sites from an amino-acid sequence.

        The sequence is searched in every peptide fragment of every chain
        (fragments are the continuous stretches built by CaPPBuilder, so a
        match never spans a chain break). Every exact match is a target
        site, located at the average coordinate of the atoms of the matched
        residues (method "average").

        Parameters
        ----------
        target_name : str
            Name for the target.
        sequence : str
            Epitope sequence to search for (one-letter codes).
        **kwargs
            Optional fluorophore and labeling_efficiency, stored with the
            target, and method passed to summarize_epitope_atoms.
        """
        target_seq = sequence
        method = "average"
        if "method" in kwargs.keys():
            method = kwargs["method"]
        label_name = target_name
        try:
            fluorophore = kwargs["fluorophore"]
        except:
            fluorophore = None
        try:
            labeling_efficiency = kwargs["labeling_efficiency"]
        except:
            labeling_efficiency = None
        print(f"Searching for sequence: {target_seq}")
        if self.chains_dict is None:
            self.generate_chains_sequences()
        if self.assembly_refpt is None:
            self.generate_assembly_reference_point()
        if self.assembly_operations is None:
            self.generate_assemmbly_operations()
        epitopes_list = []
        for chains in self.struct:
            for chain in chains:
                for peptide in self.ppgen.build_peptides(chain):
                    peptide_sequence = str(peptide.get_sequence())
                    start = peptide_sequence.find(target_seq)
                    while start != -1:
                        # residues of the match, indexed within the fragment
                        matched = peptide[start : start + len(target_seq)]
                        coords_match = [
                            atom.get_vector().get_array()
                            for residue in matched
                            for atom in residue
                        ]
                        epitopes_list.append(np.array(coords_match))
                        start = peptide_sequence.find(target_seq, start + 1)
        # print(len(epitopes_list))
        # print(f"Summarizing epitopes location with method {method}")
        summarised_epitopes = cif_builder.summarize_epitope_atoms(
            epitopes_list, method=method
        )
        colour = set_colorplot(self.plotting_params)
        if self.assymetric_defined:
            print("Generating symmetry partners for epitopes parsed")
            epitopes_locations_assembly = cif_builder.sym_transforms_numeric_only(
                self.assembly_operations,
                summarised_epitopes,
                show_transforms_used=False,
            )
            self.label_targets[label_name] = self._wrapup_label_dictionary(
                epitopes_locations_assembly, labeling_efficiency, fluorophore
            )
            label_plotting_params = dict(
                plotsize=20, plotalpha=1, plotmarker="o", plotcolour=colour
            )
            self.plotting_params[label_name] = label_plotting_params
        else:
            self.label_targets[label_name] = self._wrapup_label_dictionary(
                summarised_epitopes, labeling_efficiency, fluorophore
            )
            label_plotting_params = dict(
                plotsize=20, plotalpha=1, plotmarker="o", plotcolour=colour
            )
            self.plotting_params[label_name] = label_plotting_params

    def _wrapup_label_dictionary(
        self, coordinates, labeling_efficiency, fluorophore, normals=None
    ):
        label_dictionary = dict(
            coordinates=coordinates,  # this makes the difference
            labeling_efficiency=labeling_efficiency,
            fluorophore=fluorophore,
            normals=normals,
        )
        return label_dictionary

    # generate targets from label info
    def gen_Targets(self, target_name,  target_type, target_value, **kwargs):
        """
        Generate targets for labelling based on the type of target.

        Parameters
        ----------
        target_name : str
            Name for the target.
        target_type : str
            Type of target ("Atom_residue" or "Sequence").
        target_value : Any
            For "Atom_residue", a dict of gen_targets_by_atoms arguments
            (residues, atoms, position, chains); for "Sequence", the
            sequence.
        **kwargs
            Ignored.
        """
        # call the generator depending on the target type
        if target_type == "Atom_residue":
            #print(target_value)
            self.gen_targets_by_atoms(target_name, **target_value)
        elif target_type == "Sequence":
            self.gen_targets_by_sequence(
                target_name=target_name,
                sequence=target_value)
        else:
            print(f"Label type {target_type} is not a valid label")

    def get_target_coords(self, targetid: str):
        """
        Get coordinates for a specific target.

        Parameters
        ----------
        targetid : str
            Target identifier.

        Returns
        -------
        numpy.ndarray
            Coordinates of the target.
        """
        return self.label_targets[targetid]["coordinates"]

    def get_target_normals(self, targetid: str):
        """
        Get normals for a specific target.

        Parameters
        ----------
        targetid : str
            Target identifier.

        Returns
        -------
        numpy.ndarray or None
            Normals of the target, or None if not assigned.
        """
        return self.label_targets[targetid]["normals"]

    def get_target_colour(self, targetid: str):
        """
        Get plotting colour for a specific target.

        Parameters
        ----------
        targetid : str
            Target identifier.

        Returns
        -------
        str
            Colour code.
        """
        return self.plotting_params[targetid]["plotcolour"]

    def set_labefficiency(self, targetname: str, newefficiency: float):
        """
        Set the labelling efficiency stored with a target.

        Parameters
        ----------
        targetname : str
            Target identifier.
        newefficiency : float
            New labelling efficiency value.
        """
        self.label_targets[targetname]["labeling_efficiency"] = newefficiency

    # visualisation
    def show_target_labels(
        self,
        labelnames: str = None,
        with_assembly_atoms=False,
        assembly_fraction=0.01,
        reference_point=True,
        view_init=[0, 0, 0],
        axesoff=True,
        show_axis=True,
        with_normals=False,
        return_plot=False,
        axis_object=None,
        target_size = None,
        target_plotcolour = None,
        atoms_size = None,
        atoms_alpha = None,
    ):
        """
        Visualise target sites and optionally assembly atoms and reference point.

        Parameters
        ----------
        labelnames : str, optional
            If None (default), show all targets; any other value shows no
            targets.
        with_assembly_atoms : bool, optional
            If True, show assembly atoms. Default is False.
        assembly_fraction : float, optional
            Fraction of assembly atoms to show. Default is 0.01.
        reference_point : bool, optional
            If True, show the reference point. Default is True.
        view_init : list of int, optional
            Initial view angles [elev, azim, roll]. Default is [0, 0, 0].
        axesoff : bool, optional
            If True, hide axes. Default is True.
        show_axis : bool, optional
            If True, show the axis. Default is True.
        with_normals : bool, optional
            If True, show normals. Default is False.
        return_plot : bool, optional
            If True, return the matplotlib figure. Default is False.
        axis_object : matplotlib 3D axis, optional
            Axis to plot on; if given, it is returned.
        target_size, target_plotcolour : optional
            Marker size and colour of the targets (stored in
            plotting_params).
        atoms_size, atoms_alpha : optional
            Marker size and alpha of the assembly atoms (stored in
            plotting_params).

        Returns
        -------
        matplotlib 3D axis, matplotlib.figure.Figure or None
            The axis if axis_object is given, else the figure if
            return_plot is True, otherwise None.
        """
        if axis_object is not None:
            ax = axis_object
        else:
            fig = plt.figure()
            ax = fig.add_subplot(111, projection="3d")
        if labelnames is None:
            for trgt in list(self.label_targets.keys()):
                if target_size is not None:
                    self.plotting_params[trgt]["plotsize"] = target_size
                if target_plotcolour is not None:
                    self.plotting_params[trgt]["plotcolour"] = target_plotcolour
                if with_normals:
                    draw_nomral_segments(
                        [self.get_target_normals(trgt), self.get_target_coords(trgt)],
                        ax,
                        colors=["grey", self.get_target_colour(trgt)],
                    )
                else:
                    add_ax_scatter(
                        ax,
                        format_coordinates(
                            self.get_target_coords(trgt), **self.plotting_params[trgt]
                        ),
                    )
        if with_assembly_atoms:
            print(f"Showing {assembly_fraction*100}% of the total atoms")
            atoms_subset = arrays.sample_array(
                self.assembly_atoms, assembly_fraction
            )
            if atoms_size is not None:
                self.plotting_params["assemblyatoms"]["plotsize"] = atoms_size
            if atoms_alpha is not None:
                self.plotting_params["assemblyatoms"]["plotalpha"] = atoms_alpha
            add_ax_scatter(
                ax,
                format_coordinates(
                    atoms_subset, **self.plotting_params["assemblyatoms"]
                ),
            )
        if reference_point:
            print(f"Reference point at {self.assembly_refpt}")
            ax.scatter(
                self.assembly_refpt[0],
                self.assembly_refpt[1],
                self.assembly_refpt[2],
                c="k",
                label="Reoriented",
                s=20,
                marker="x",
            )
            self.assembly_refpt
        if show_axis:
            draw1nomral_segment(self.axis, ax, lenght=150, colors=["g", "y"])
        ax.view_init(elev=view_init[0], azim=view_init[1], roll=view_init[2])
        ax.set_box_aspect(
            [ub - lb for lb, ub in (getattr(ax, f"get_{a}lim")() for a in "xyz")]
        )
        if axesoff:
            ax.set_axis_off()
        if axis_object is not None:
            return ax
        else:
            if return_plot:
                plt.close()
                return fig
            else:
                fig.show

    def show_assembly_atoms(
        self, assembly_fraction=0.01, view_init=[0, 0, 0], axesoff=True, return_plot=False, show_axis=False
    ):
        """
        Visualise a fraction of the assembly atoms.

        Parameters
        ----------
        assembly_fraction : float, optional
            Fraction of assembly atoms to show. Default is 0.01.
        view_init : list of int, optional
            Initial view angles [elev, azim, roll]. Default is [0, 0, 0].
        axesoff : bool, optional
            If True, hide axes. Default is True.
        return_plot : bool, optional
            If True, return the figure instead of showing it. Default is
            False.
        show_axis : bool, optional
            If True, draw the structure axis. Default is False.

        Returns
        -------
        matplotlib.figure.Figure or None
            The figure if return_plot is True, otherwise None.
        """
        print(f"Showing {assembly_fraction*100}% of the total atoms")
        fig = plt.figure()
        ax = fig.add_subplot(111, projection="3d")
        atoms_subset = arrays.sample_array(
            self.assembly_atoms, assembly_fraction
        )
        add_ax_scatter(
            ax,
            format_coordinates(atoms_subset, **self.plotting_params["assemblyatoms"]),
        )
        if show_axis:
            draw1nomral_segment(self.axis, ax, lenght=150, colors=["g", "y"])
        ax.view_init(elev=view_init[0], azim=view_init[1], roll=view_init[2])
        ax.set_box_aspect(
            [ub - lb for lb, ub in (getattr(ax, f"get_{a}lim")() for a in "xyz")]
        )
        if axesoff:
            ax.set_axis_off()
        if return_plot:
            plt.close()
            return fig
        else:
            fig.show()

    def create_instance_builder(self, write=False, savingdir=None):
        """
        Create a dictionary with information from target sites, their normals, axis, reference point, etc.
        This dictionary can be used as source for labelled structures in the simulation. 

        Parameters
        ----------
        write : bool, optional
            If True, write the builder to instance_builder_<title>.yaml.
            Default is False.
        savingdir : str, optional
            Directory to save the YAML file. If None, uses current working directory.

        Returns
        -------
        dict
            Instance builder dictionary.
        """
        targets = dict()
        for target_name, value in self.label_targets.items():
            targets[target_name] = dict(
                coordinates=value["coordinates"], normals=value["normals"]
            )
        instance_builder = builder_format(
            targets, self.assembly_refpt, self.scale, self.axis, self.identifier
        )
        if write:
            if savingdir is None:
                savingdir = os.getcwd()
            filename = savingdir + "/instance_builder_" + str(self.identifier) + ".yaml"
            with open(filename, "w") as file:
                print(f"Builder saved in: {filename}")
                yaml.dump(instance_builder, file)
        return instance_builder


class MolecularReplicates(MolecularStructureParser):
    def __init__(self, pdbxinfo):
        """
        Initialize a MolecularReplicates object from structure information.

        Parameters
        ----------
        pdbxinfo : dict
            Dictionary with "file", "title", "format" and "ID" (see
            initialise_parsers).
        """
        MolecularStructureParser.__init__(self)
        self.initialise_parsers(pdbxinfo)
        self.replicates = 1
        self.label_names = []
        self.plotcolours = {}
        self.label_fluorophore = {}

    def add_label(self, labelobj: Label):
        """
        Add a label to the molecular structure and generate its targets
        (named after the label).

        Parameters
        ----------
        labelobj : Label
            Label object to add.
        """
        #prepare target value from label object
        self.gen_Targets(
            target_name=labelobj.get_name(),
            target_type=labelobj.get_target_type(),
            target_value=labelobj.params["target"]["value"]
            )
        self.label_names.append(labelobj.get_name())
        self.plotcolours[labelobj.get_name()] = labelobj.get_plotcolour()
        self.label_fluorophore[labelobj.get_name()] = labelobj.get_fluorophore()

    def assign_normals2targets(self, target: str = None):
        """
        Assign normals to targets using the method in normals_params["mode"].

        Modes:
            "scaling": direction from the centroid of the target sites
                (suited to convex shapes).
            "local_plane": normal of a plane fitted to the nearest target
                sites (suited to any surface, including flat ones). On flat
                surfaces, normals point to the side of
                normals_params["normal_vector"], or of the structure axis
                if no vector is set.
            "global": the same vector, normals_params["normal_vector"],
                for every site.
            "structure_axis": the structure axis direction for every site.

        Normals are not changed for an unknown mode.

        Parameters
        ----------
        target : str, optional
            Specific target to assign normals to. If None, assign to all.
        """
        print(f"Assigning normals to targets with method: {self.normals_params['mode']}")
        if target is None:
            target_names = list(self.label_targets.keys())
        else:
            target_names = [target]
        for target_name in target_names:
            normals = self._compute_target_normals(
                self.label_targets[target_name]["coordinates"]
            )
            if normals is not None:
                self.label_targets[target_name]["normals"] = normals

    def _compute_target_normals(self, coordinates):
        """
        Compute normals for target sites with the method in normals_params.

        Parameters
        ----------
        coordinates : numpy.ndarray
            Nx3 array of target site coordinates.

        Returns
        -------
        numpy.ndarray or None
            Nx3 array of normals, or None if normals_params["mode"] is not
            a known mode (the existing normals are then kept).
        """
        mode = self.normals_params["mode"]
        if mode == "scaling":
            return normals_by_scaling(coordinates)
        elif mode == "local_plane":
            reference_vector = self.normals_params["normal_vector"]
            if reference_vector is None:
                reference_vector = self.axis["direction"]
            return normals_by_local_plane(
                coordinates,
                n_neighbours=self.normals_params.get("n_neighbours", 10),
                reference_vector=reference_vector,
            )
        elif mode == "global":
            return global_normal_direction(
                coordinates, normal_vector=self.normals_params["normal_vector"]
            )
        elif mode == "structure_axis":
            return global_normal_direction(
                coordinates, normal_vector=self.axis["direction"]
            )
        return None


def build_structure_cif(
    cif_file: str, struct_title: str = "", cif_id: str = "", format_type="CIF"
):
    """
    Load and parse a PDB/CIF file and build a structure object.

    Parameters
    ----------
    cif_file : str
        Path of the PDB/CIF file.
    struct_title : str, optional
        Title of the structure.
    cif_id : str, optional
        Structure ID.
    format_type : str, optional
        File format type ("CIF" or "PDB"). Default is "CIF".

    Returns
    -------
    MolecularReplicates
        Structure object, built (see build_structure).
    """
    structure_dictionary = {
        "file": cif_file,
        "title": struct_title,
        "format": format_type,
        "ID": cif_id,
    }
    Molecularstructure = MolecularReplicates(structure_dictionary)
    Molecularstructure.build_structure()
    return Molecularstructure
