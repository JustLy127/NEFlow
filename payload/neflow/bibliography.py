"""Method-aware reference registry for concise computational supporting information."""
import re

REFERENCES = {
    'neflow': 'Xu, Q.; Du, Y. NEFlow: Automated Conformer-Weighted NMR and ECD Workflows for Natural Product Structure Elucidation on Slurm Clusters. ChemRxiv 2026. DOI: 10.26434/chemrxiv.15015330/v1.',
    'xtb': 'Semiempirical Extended Tight-Binding Program Package. https://github.com/grimme-lab/xtb.',
    'gfn0': 'Pracht, P.; Caldeweyher, E.; Ehlert, S.; Grimme, S. A Robust Non-Self-Consistent Tight-Binding Quantum Chemistry Method for Large Molecules. ChemRxiv 2019. DOI: 10.26434/chemrxiv.8326202.v1.',
    'molclus': 'Lu, T. Molclus program. http://www.keinsci.com/research/molclus.html.',
    'gfn2': 'Bannwarth, C.; Ehlert, S.; Grimme, S. GFN2-xTB—An Accurate and Broadly Parametrized Self-Consistent Tight-Binding Quantum Chemical Method with Multipole Electrostatics and Density-Dependent Dispersion Contributions. J. Chem. Theory Comput. 2019, 15, 1652–1671. DOI: 10.1021/acs.jctc.8b01176.',
    'gbsa': 'Ehlert, S.; Stahn, M.; Spicher, S.; Grimme, S. Robust and Efficient Implicit Solvation Model for Fast Semiempirical Methods. J. Chem. Theory Comput. 2021, 17, 4250–4261. DOI: 10.1021/acs.jctc.1c00471.',
    'gaussian': 'Frisch, M. J.; et al. Gaussian 16. Gaussian, Inc., Wallingford, CT. https://gaussian.com/citation/.',
    'b3lyp': 'Becke, A. D. Density-functional Thermochemistry. III. The Role of Exact Exchange. J. Chem. Phys. 1993, 98, 5648–5652. DOI: 10.1063/1.464913.',
    'lyp': 'Lee, C.; Yang, W.; Parr, R. G. Development of the Colle–Salvetti Correlation-energy Formula into a Functional of the Electron Density. Phys. Rev. B 1988, 37, 785–789. DOI: 10.1103/PhysRevB.37.785.',
    'd3': 'Grimme, S.; Antony, J.; Ehrlich, S.; Krieg, H. A Consistent and Accurate Ab Initio Parametrization of Density Functional Dispersion Correction (DFT-D) for the 94 Elements H–Pu. J. Chem. Phys. 2010, 132, 154104. DOI: 10.1063/1.3382344.',
    'd3bj': 'Grimme, S.; Ehrlich, S.; Goerigk, L. Effect of the Damping Function in Dispersion Corrected Density Functional Theory. J. Comput. Chem. 2011, 32, 1456–1465. DOI: 10.1002/jcc.21759.',
    'pcm': 'Tomasi, J.; Mennucci, B.; Cammi, R. Quantum Mechanical Continuum Solvation Models. Chem. Rev. 2005, 105, 2999–3094. DOI: 10.1021/cr9904009.',
    'smd': 'Marenich, A. V.; Cramer, C. J.; Truhlar, D. G. Universal Solvation Model Based on Solute Electron Density and on a Continuum Model of the Solvent Defined by the Bulk Dielectric Constant and Atomic Surface Tensions. J. Phys. Chem. B 2009, 113, 6378–6396. DOI: 10.1021/jp810292n.',
    'wb97xd': 'Chai, J.-D.; Head-Gordon, M. Long-range Corrected Hybrid Density Functionals with Damped Atom–Atom Dispersion Corrections. Phys. Chem. Chem. Phys. 2008, 10, 6615–6620. DOI: 10.1039/B810189B.',
    'cam': 'Yanai, T.; Tew, D. P.; Handy, N. C. A New Hybrid Exchange–Correlation Functional Using the Coulomb-attenuating Method (CAM-B3LYP). Chem. Phys. Lett. 2004, 393, 51–57. DOI: 10.1016/j.cplett.2004.06.011.',
    'pbe0': 'Adamo, C.; Barone, V. Toward Reliable Density Functional Methods without Adjustable Parameters: The PBE0 Model. J. Chem. Phys. 1999, 110, 6158–6170. DOI: 10.1063/1.478522.',
    'm062x': 'Zhao, Y.; Truhlar, D. G. The M06 Suite of Density Functionals for Main Group Thermochemistry, Thermochemical Kinetics, Noncovalent Interactions, Excited States, and Transition Elements: Two New Functionals and Systematic Testing of Four M06-class Functionals and 12 Other Functionals. Theor. Chem. Acc. 2008, 120, 215–241. DOI: 10.1007/s00214-007-0310-x.',
    'mpw': 'Adamo, C.; Barone, V. Exchange Functionals with Improved Long-range Behavior and Adiabatic Connection Methods without Adjustable Parameters: The mPW and mPW1PW Models. J. Chem. Phys. 1998, 108, 664–675. DOI: 10.1063/1.475428.',
    'basis_polarized': 'Hariharan, P. C.; Pople, J. A. The Influence of Polarization Functions on Molecular Orbital Hydrogenation Energies. Theor. Chim. Acta 1973, 28, 213–222. DOI: 10.1007/BF00533485.',
    'basis_triple': 'Krishnan, R.; Binkley, J. S.; Seeger, R.; Pople, J. A. Self-consistent Molecular Orbital Methods. XX. A Basis Set for Correlated Wave Functions. J. Chem. Phys. 1980, 72, 650–654. DOI: 10.1063/1.438955.',
    'basis_diffuse': 'Clark, T.; Chandrasekhar, J.; Spitznagel, G. W.; Schleyer, P. v. R. Efficient Diffuse Function-augmented Basis Sets for Anion Calculations. III. The 3-21+G Basis Set for First-row Elements, Li–F. J. Comput. Chem. 1983, 4, 294–301. DOI: 10.1002/jcc.540040303.',
    'basis_def2': 'Weigend, F.; Ahlrichs, R. Balanced Basis Sets of Split Valence, Triple Zeta Valence and Quadruple Zeta Valence Quality for H to Rn: Design and Assessment of Accuracy. Phys. Chem. Chem. Phys. 2005, 7, 3297–3305. DOI: 10.1039/B508541A.',
    'shermo': 'Lu, T.; Chen, Q. Shermo: A General Code for Calculating Molecular Thermochemistry Properties. Comput. Theor. Chem. 2021, 1200, 113249. DOI: 10.1016/j.comptc.2021.113249.',
    'multiwfn': 'Lu, T.; Chen, F. Multiwfn: A Multifunctional Wavefunction Analyzer. J. Comput. Chem. 2012, 33, 580–592. DOI: 10.1002/jcc.22885.',
    'multiwfn2024': 'Lu, T. A Comprehensive Electron Wavefunction Analysis Toolbox for Chemists, Multiwfn. J. Chem. Phys. 2024, 161, 082503. DOI: 10.1063/5.0216272.',
    'giao': 'Wolinski, K.; Hinton, J. F.; Pulay, P. Efficient Implementation of the Gauge-independent Atomic Orbital Method for NMR Chemical Shift Calculations. J. Am. Chem. Soc. 1990, 112, 8251–8260. DOI: 10.1021/ja00179a005.',
    'dp4': 'Grimblat, N.; Zanardi, M. M.; Sarotti, A. M. Beyond DP4: An Improved Probability for the Stereochemical Assignment of Isomeric Compounds Using Quantum Chemical Calculations of NMR Shifts. J. Org. Chem. 2015, 80, 12526–12534. DOI: 10.1021/acs.joc.5b02396.'
}


def route_references(route):
    text = str(route).lower()
    keys = []
    if 'cam-b3lyp' in text: keys += ['cam']
    elif 'b3lyp' in text: keys += ['b3lyp', 'lyp']
    if 'wb97xd' in text: keys += ['wb97xd']
    if 'pbe1pbe' in text: keys += ['pbe0']
    if 'm062x' in text: keys += ['m062x']
    if 'mpw1pw91' in text: keys += ['mpw']
    if 'gd3bj' in text: keys += ['d3', 'd3bj']
    if '6-31' in text: keys += ['basis_polarized']
    if '6-311' in text: keys += ['basis_triple']
    if re.search(r'6-31(?:1)?\+', text): keys += ['basis_diffuse']
    if 'def2' in text: keys += ['basis_def2']
    if 'smd' in text: keys += ['smd']
    elif 'scrf' in text: keys += ['pcm']
    if 'giao' in text: keys += ['giao']
    return list(dict.fromkeys(keys))


class Registry:
    def __init__(self): self.keys = []

    def cite(self, keys):
        numbers = []
        for key in dict.fromkeys(keys):
            if key not in REFERENCES: raise ValueError('Unknown SI reference: ' + key)
            if key not in self.keys: self.keys.append(key)
            numbers.append(self.keys.index(key) + 1)
        return ','.join(map(str, numbers))

    def entries(self): return [(i+1, key, REFERENCES[key]) for i, key in enumerate(self.keys)]
