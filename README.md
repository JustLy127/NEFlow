# NEFlow

> **Preprint:** Xu, Q.; Du, Y. *NEFlow: Automated Conformer-Weighted NMR and ECD Workflows for Natural Product Structure Elucidation on Slurm Clusters.* ChemRxiv **2026**, DOI: [10.26434/chemrxiv.15015330/v1](https://doi.org/10.26434/chemrxiv.15015330/v1).

NEFlow 1.5.2 connects conformer searching, quantum-chemical calculations and Boltzmann averaging for NMR and electronic circular dichroism (ECD). It runs on a Linux Slurm cluster. A chemist supplies a stereochemically defined structure, chooses the spectroscopy and reviews the calculation plan before submitting it.

## Install on a Slurm cluster

### 1. Prepare the login session

On GitHub, choose **Code → Download ZIP**. Unpack the English source on shared storage visible to the cluster's compute nodes. Open a terminal in the directory containing `install.sh`. You can also use a Git clone.

Ask your cluster administrator for your **Slurm partition**, access to **Gaussian 16**, and **CPython 3.12** with virtual-environment support (reference version 3.12.9). Load the appropriate site modules if required. These commands show the available partitions and locate the two executables in your current session.

```bash
sinfo -s
type -P g16
python3.12 --version
```

Save the full path printed for `g16` for the installation prompt. If that command prints nothing, ask your center for its Gaussian module or executable path. The separate `g16root` setting, when required by your center, points to a directory. If Python 3.12 has a different executable name, set `NEFLOW_PYTHON` to its absolute path before running the installer.

### 2. Put the downloads in one directory

**Shermo 2.6.2 for Linux x86-64 is included** in both the installer archive and the GitHub source ZIP. NEFlow installs it automatically and writes the thermochemistry settings for each NMR or ECD job.

Put the following Linux x86-64 downloads in `dependencies/` beside `install.sh`. [Dependency download checklist](THIRD_PARTY.md#downloads-for-the-interactive-installer)

| Files to place there | What NEFlow reads |
| --- | --- |
| xTB 6.7.1 Linux binary distribution | The executable and GFN parameter files |
| Molclus 1.14 Linux distribution | Molclus, gentor and isostat |
| Multiwfn noGUI, build 2026.10.18 | The Linux executable and matching `settings.ini` |
| NumPy 2.2.6 and openbabel-wheel 3.1.1.23 | Both CPython 3.12 Linux wheels, in their original `.whl` files |

For the native programs you can supply the distribution archives or their unpacked folders. With `.7z` downloads, the server needs `7zz` or `7z` to read the archive. Alternatively unpack it first, keeping the directory layout and Linux executable permissions. Keep the dependency directory at a stable location accessible to compute nodes throughout the installation's lifetime.

**Already have an authorized older NEFlow Linux package?** On the same cluster, place its inner `packages/native.tar.gz` in `dependencies/` to supply xTB, Molclus and Multiwfn. NEFlow uses its bundled Shermo even when that archive contains an older copy. For a move to another center, extract just the permitted programs and notices using the linked instructions. [Reuse an older package](THIRD_PARTY.md#reuse-an-authorized-older-package)

### 3. Install and open the wizard

```bash
bash install.sh
```

Enter the **installation directory**, **Slurm partition** and **absolute Gaussian 16 executable path** when prompted. Press Enter to accept a value shown in brackets. The default workspace is `NEFlow-installed/` inside the source directory. Choose advanced settings if the cluster requires a Slurm account or QoS, a Gaussian module or a custom Gaussian environment. Installation checks the programs and records their versions. With both wheels available locally, installation works offline. If neither is supplied, the installer uses the configured Python package index.

After installation succeeds, open the English project wizard from the same source directory.

```bash
bash start.sh
```

To repeat the installation checks later, run the following for the default workspace. For a custom workspace, replace the quoted path with the installation directory you chose.

```bash
bash install.sh --check-only --prefix "$PWD/NEFlow-installed"
```

The installation report is `reports/INSTALLATION.json` inside that workspace. It records which software passed preflight and the fingerprints of the programs used. A molecular calculation begins when you submit a project in the wizard.

### Existing site tools and unattended installation

Cluster administrators can copy `site.example.json` to `site.local.json`, edit the workspace, scheduler and Gaussian fields, and set absolute paths in `native` for existing shared software. Omit `native.Shermo` to use the bundled executable. To deliberately select a site-managed copy, specify the absolute path to its Shermo 2.6.2 executable. To discover the other native programs from `dependencies/`, omit the whole `native` object. Run from the source directory.

```bash
bash install.sh --config site.local.json
```

Use `--dependencies /shared/path/to/downloads` to select another input directory, or `--wheelhouse /shared/path/to/wheels` for a separate collection of offline wheels. Keep the local configuration on your cluster. By default the installer compares the six native executables, both GFN parameter files and Multiwfn settings with the [reference fingerprints](native-reference.json). If your center has rebuilt the same release, an administrator can review its provenance and explicitly pass `--allow-site-builds`. The report records the differences.

This installer uses Shermo 2.6.2 for new thermochemistry calculations. NEFlow writes the NMR or ECD settings for each calculation, including the frequency scale factors for the project's optimization and frequency method. When reviewing an older project, NEFlow can also read thermal outputs produced by Shermo 2.3.4. To upgrade an existing installation, unpack this edition in a separate source directory and choose a fresh installation directory at the prompt.

| Default optimization and frequency method | Zero-point energy (`sclZPE`) | Thermal energy increment (`sclheat`) | Entropy (`sclS`) |
| --- | ---: | ---: | ---: |
| NMR · B3LYP/6-31G(d) | 0.9806 | 0.9989 | 1.0015 |
| ECD · B3LYP-D3(BJ)/6-311G(d,p), IEFPCM | 0.9888 | 1.0062 | 1.0104 |

Both profiles use 298.15 K, 1.0 atm, `sclCV=1.0` and Grimme entropy interpolation (`ilowfreq=2`, `intpvib=100` cm⁻¹). NEFlow sets `imagreal=0` and supplies each conformer's single-point electronic energy to Shermo. Appending a new shielding or TDDFT method reuses the original thermal populations.

## Start a project

Supply one connected 3D structure in MOL, MOL2 or single-record SDF format, with explicit hydrogens and defined stereochemistry. Place it in the installation's `inbox/` directory or enter an absolute path on the cluster. Use a separate project for each stereoisomer and spectroscopy mode. The validated spin state is a closed-shell singlet.

1. Choose **New NMR** or **New ECD**. Select the input, give the project a name and enter the solvent, charge and spin multiplicity.
2. Choose the property method and basis set. For ECD, also choose the rotatory-strength representation, spectral width and wavelength range.
3. Review the structure analysis. Select systematic torsion scanning, multistart molecular dynamics (MD), or both. The wizard can suggest a starting plan from the available torsions and ring flexibility.
4. Review the search, electronic-structure methods, cutoffs and per-stage resources. Select **Save and start** to submit. The save-only option records a plan without submitting calculations.
5. Use the status menu to monitor stages and job IDs. Open **Continue existing project** to inspect an interruption or append a method to a completed project.

## What happens in a calculation

| Stage | Contribution to the result |
| --- | --- |
| Search and screening | gentor scans torsional combinations. In the MD branch the workflow screens sampled frames, isolates invalid geometries and sends accepted frames through GFN0-xTB optimization and deduplication. gentor candidates enter GFN2-xTB directly. |
| Ensemble selection | GFN2-xTB optimizes the candidates. Geometry and energy screening select the low-energy ensemble for DFT. |
| Optimization and frequencies | Gaussian optimizes each selected structure and calculates frequencies. NEFlow checks convergence, frequencies, atom mapping and stereochemistry, and merges duplicates when the evidence supports the merge. The representative keeps its conformer identifier. |
| Populations | Single-point electronic energies and Shermo thermochemical corrections give the relative free energies used for Boltzmann weighting. |
| NMR | Gaussian calculates GIAO isotropic shielding at the selected level for each retained conformer. NEFlow reports atom-labelled, conformer-weighted shieldings (σ, ppm). Chemical-shift calibration and DP4+ use additional inputs outside this workflow. |
| ECD | Gaussian TDDFT supplies transitions and rotatory strengths. NEFlow combines the broadened conformer spectra with their populations and reports the spectrum for each selected method. The wizard initially offers 200–400 nm. |

For the original calculation open `projects/<project>/results/report.html`. It links the scientific settings and outputs, including conformer populations, atom numbering, tables and Word supporting information. To compare another NMR or ECD method within the corresponding project, select the append option. This reuses the verified geometries, energies and populations, runs the new property calculations, and writes a separate results directory.

## Interrupted optimizations

Inspect the stage and conformer reported in the wizard. For manual recovery of a failed optimization or frequency calculation, supply the Gaussian input actually used and the complete output log for the affected conformer. Preserve atom order, charge, multiplicity and the project's final level of theory. Follow the wizard for combined or separate optimization and frequency logs. It checks the repaired result before proceeding.

NEFlow recognizes completed Slurm arrays through accounting records when an old job ID has left the queue. It also recognizes Gaussian's final Link 103 check in an internal frequency step and validates the correspondence of the optimization and frequency geometries.

## Changes in 1.5.2

- Single-conformer ECD accepts the native Multiwfn curve export at unit population. A verified retained export can be used to finish the CSV, SVG, HTML and Word reports without rerunning Gaussian or Multiwfn. Short-wavelength coverage remains advisory.
- Multistart MD screens severe nonbonded contacts involving hydrogen before preoptimization. Failed automatic torsion candidates are recorded and skipped when the audited evidence supports rejection. Original and supplied starts still require successful preoptimization.
- Interrupted workers can recover verified Shermo output without rerunning Shermo. The Opt diagnostic identifies successful Gaussian calculations awaiting worker completion or audit receipt reconciliation.

## Citation, licensing and research data

If you use NEFlow in your research, please cite:

> Xu, Q.; Du, Y. NEFlow: Automated Conformer-Weighted NMR and ECD Workflows for Natural Product Structure Elucidation on Slurm Clusters. *ChemRxiv* **2026**. DOI: [10.26434/chemrxiv.15015330/v1](https://doi.org/10.26434/chemrxiv.15015330/v1).

Please also cite the external quantum-chemistry programs and computational methods used in your calculations (automatically compiled in the generated Word SI). The NEFlow code is released under GPL-2.0-only. Shermo is distributed as a separate executable under its author's terms. [NEFlow citation](CITATION.cff) · [NEFlow license](LICENSE) · [Shermo license](vendor/shermo-2.6.2-linux-x86_64/LICENSE.txt) · [Dependency and citation guide](THIRD_PARTY.md)

Keep molecular structures, project directories, calculation inputs and logs, spectra and supporting information on your approved research storage. When reporting an issue, describe the software behavior and remove research data from any material you share.
