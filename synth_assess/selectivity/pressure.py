import os
from matcalc._eos import EOSCalc
from matcalc import load_fp
from pydmclab.core.query import MPQuery
from pydmclab.core.struc import StrucTools
from pydmclab.core.comp import CompTools
from pydmclab.mlp.mace.dynamics import MACERelaxer
from pymatgen.core import Structure
from pymatgen.analysis.elasticity.strain import Deformation
import numpy as np
import matplotlib.pyplot as plt

class StructureHofP:
    def __init__(
            self,
            struc = None,
            formula = None,
            P_GPa_list = [0,1,2,3,4,5,10],
            strain_list = [-0.3,-0.25,
                           -0.2,-0.15,-0.125,-0.1,
                           -0.09,-0.08,-0.07,-0.06,
                           -0.05,-0.04,-0.03,-0.035, 
                           -0.025,-0.02,-0.015,-0.01,
                           -0.005],
            api = None
            ):
        """struc_type = Structure object"""
        """strain_list refers to volume, not linear isotropic strain and must be converted"""
        
        if not struc:
            if not formula:
                print("Warning:no structure or formula given")
            else:
                api = self.api
                formula = self.formula
                struc = Structure.from_dict(self.formula_strucs()['structure'])

        self.P_GPa_list = P_GPa_list
        GPA_TO_EVA3 = 1 / 160.21766208
        self.P_list = [pressure*GPA_TO_EVA3 for pressure in P_GPa_list]
        self.strain_list = strain_list
        self.relaxer = MACERelaxer(models="medium",device="cpu")
        self.struc = self.relaxer.relax(
            struc,
            fmax = 0.03,
            steps = 2500,
            verbose = False
            )

        
    def compress(self):
        relaxer = self.relaxer
        initial_struc = Structure.from_dict(self.struc['final_structure'])
        strain_list = [(1 + strain) ** (1 / 3) - 1 
                       for strain in self.strain_list]
        print(strain_list)
        V = [initial_struc.volume]
        E = [self.struc['final_energy']]
        for strain in strain_list:
            st_strained = initial_struc.copy().apply_strain(strain,inplace=False)
            st_strained = relaxer.relax(
                st_strained,
                fmax = 0.03,
                steps = 2500,
                verbose = False,
                relax_cell = False
            )
            V.append(st_strained['final_structure']['lattice']['volume'])
            E.append(st_strained['final_energy'])

        return np.array(V),np.array(E)

    def eos_fit(self,V,E):
        min_indices = []
        for pressure in self.P_list:
            if pressure > 0:
                H = E + pressure*V
                min_indices.append(np.argmin(H))
        print(min_indices)
        if np.all([1 < x < len(V)-2 for x in min_indices]):
            return min_indices
        else:
            print('Warning: strain does not encompass volume change')
            return []


    def eos_data(self):
        # EOS fitting with MatCalc (using MACE)
        struc = self.struc
        P_list = self.P_list
        V,E = self.compress()
        idx = np.argsort(V)
        V,E = V[idx],E[idx]
        print(V,E)
        min_ind = self.eos_fit(V,E)
        if min_ind:
            H_min = [
                E[i] + pressure * V[i]
                for pressure, i in zip(P_list, min_ind)
            ]
            V_min = [V[i] for i in min_ind]
            return V_min, H_min
        print('minimum not found')
        return [],[]

    def formula_strucs(self):
        mpq = MPQuery(self.api)
        data = mpq.get_data(search_for = self.formula,
                        max_Ehull = 0.2,
                        max_polymorph_energy = 0.2,
                        max_strucs_per_cmpd = 1,
                        max_sites_per_structure= 100,
                        properties= ['energy_per_atom'],
                        additional_criteria = {"thermo_types":["GGA_GGA+U"], "theoretical":False})
        d_list = []
        for k in data:
            d_list.append({'structure':data[k]['structure'], 
                            'id':k,
                            'n_atoms': len(data[k]['structure']['sites']),
                            'H_per_atom': data[k]['E_mp'],
                            'V': data[k]['volume']})
        return Structure.from_dict(d_list[0]['structure'])
    
    

class OrientedShear:
    """
    Search for the shear orientation that maximizes
    deformation of a crystal structure.

    The deformation gradient is:

        F = I + gamma * s ⊗ n

    where s is the normalized Cartesian displacement
    direction and n is the normalized Cartesian plane
    normal.

    Parameters
    ----------
    structure : pymatgen Structure
        Initial crystal structure.
    directions : list of Miller directions
        Candidate [u, v, w] displacement directions.
    planes : list of Miller indices
        Candidate (h, k, l) shear planes.
    gamma : float
        Dimensionless shear magnitude.
    criterion : str
        "metric" or "bond_distance".
    orthogonality_tol : float
        Tolerance for s · n = 0.
    """

    def __init__(
        self,
        struc,
        directions = None,
        planes = None,
        gamma=0.05,
        criterion="metric",
        orthogonality_tol=1e-6,
    ):

        dir_list = [[1, 0, 0],[0, 1, 0],[0, 0, 1],
                [1, 1, 0],[1, 0, 1],[0, 1, 1],
                [1, 1, 1]]
        if not directions:
            directions = dir_list
        if not planes:
            planes = dir_list
        self.structure = struc
        self.directions = directions
        self.planes = planes
        self.gamma = gamma
        self.criterion = criterion
        self.orthogonality_tol = orthogonality_tol
        self.results = []
        self.best_result = None

    @staticmethod
    def _normalize(vector):
        vector = np.asarray(vector, dtype=float)
        norm = np.linalg.norm(vector)

        if norm == 0:
            raise ValueError("Cannot normalize a zero vector.")

        return vector / norm

    def cartesian_direction(self, uvw):
        """
        Convert [u, v, w] to a Cartesian direction.
        """
        vector = np.asarray(uvw, dtype=float) @ (
            self.structure.lattice.matrix
        )
        return self._normalize(vector)

    def cartesian_normal(self, hkl):
        """
        Convert (h, k, l) to a Cartesian reciprocal-space normal.
        """
        vector = np.asarray(hkl, dtype=float) @ (
            self.structure.lattice
            .reciprocal_lattice_crystallographic.matrix
        )
        return self._normalize(vector)

    def deformation_matrix(self, s, n):
        """
        Construct F = I + gamma * s ⊗ n.
        """
        return (
            np.eye(3)
            + self.gamma * np.outer(s, n)
        )

    def metric_score(self, deformed_structure):
        """
        Relative Frobenius change in the lattice metric.
        """
        L0 = self.structure.lattice.matrix
        L1 = deformed_structure.lattice.matrix

        G0 = L0 @ L0.T
        G1 = L1 @ L1.T

        return np.linalg.norm(G1 - G0) / np.linalg.norm(G0)

    def bond_distance_score(self, deformed_structure):
        """
        Maximum relative change in nearest-neighbor
        distances, using corresponding sites.

        This compares the distances between the same
        pairs of sites before and after deformation.
        """
        original = self.structure
        deformed = deformed_structure

        distances_original = []
        distances_deformed = []

        for i in range(len(original)):
            for j in range(i + 1, len(original)):
                d0 = original.get_distance(i, j)
                d1 = deformed.get_distance(i, j)

                if d0 > 1e-8:
                    distances_original.append(d0)
                    distances_deformed.append(d1)

        d0 = np.asarray(distances_original)
        d1 = np.asarray(distances_deformed)

        return np.max(np.abs(d1 - d0) / d0)

    def score(self, deformed_structure):
        if self.criterion == "metric":
            return self.metric_score(deformed_structure)

        elif self.criterion == "bond_distance":
            return self.bond_distance_score(deformed_structure)

        else:
            raise ValueError(
                f"Unknown criterion: {self.criterion}"
            )

    def all_shear_orientations(self):
        """
        Evaluate all valid shear orientations.

        Returns
        -------
        dict
            Best result, including the deformed structure.
        """
        self.results = []

        for uvw in self.directions:
            s = self.cartesian_direction(uvw)

            for hkl in self.planes:
                n = self.cartesian_normal(hkl)

                # Require the displacement direction to lie
                # in the shear plane.
                if abs(np.dot(s, n)) > self.orthogonality_tol:
                    continue

                F = self.deformation_matrix(s, n)

                deformation = Deformation(F)

                deformed_structure = (
                    deformation.apply_to_structure(
                        self.structure
                    )
                )

                score = self.score(deformed_structure)

                result = {
                    "direction": tuple(uvw),
                    "plane": tuple(hkl),
                    "s_cart": s,
                    "n_cart": n,
                    "gamma": self.gamma,
                    "F": F,
                    "deformation": deformation,
                    "structure": deformed_structure,
                    "score": score,
                }

                self.results.append(result)

        if not self.results:
            raise ValueError(
                "No valid shear orientations found."
            )

        self.best_result = max(
            self.results,
            key=lambda result: result["score"],
        )

        return self.best_result

    def get_best_structure(self):
        """
        Return the structure corresponding to the
        best-scoring shear orientation.
        """
        if self.best_result is None:
            raise RuntimeError(
                "Run the search first using run()."
            )

        return self.best_result["structure"]
