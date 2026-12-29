# Software versions, acquisition and citation

NEFlow 1.5.2 orchestrates programs installed on a Linux x86-64 Slurm cluster. The table identifies the reference software used to prepare this release. Use the listed version, edition and build when reproducing the environment. Record the versions actually used in a publication, including any substitutions. [NEFlow installation instructions](README.md)

## Downloads for the interactive installer

NEFlow includes the Linux x86-64 Shermo 2.6.2 executable and its original license. The installation needs only the downloads listed below. Place them in `dependencies/` in the NEFlow source directory on the cluster and run `bash install.sh`. The installer accepts native archives or unpacked distributions. Arrange access to the center's licensed Gaussian 16, Slurm clients and CPython 3.12. [Step-by-step installation](README.md#install-on-a-slurm-cluster)

| Download | What to obtain |
| --- | --- |
| xTB 6.7.1 | The downloadable Linux binary distribution includes the reference executable and parameters. [Download the Linux tar.xz archive](https://github.com/grimme-lab/xtb/releases/download/v6.7.1/xtb-6.7.1-linux-x86_64.tar.xz) |
| Molclus 1.14 | Obtain the Linux distribution containing `molclus`, `isostat` and `gentor/gentor`. Preserve the author's notices. [Download Molclus 1.14 for Linux](http://bbs.keinsci.com/kein/molclus_1.14_Linux.zip) · [Molclus author downloads](http://www.keinsci.com/research/molclus.html) |
| Multiwfn 2026.10.18 | Obtain the Linux 64-bit **noGUI** build with `Multiwfn_noGUI` and its accompanying `settings.ini`. [Multiwfn author downloads](http://sobereva.com/multiwfn/download.html) |
| NumPy 2.2.6 | Keep the wheel as downloaded. [Download the CPython 3.12 Linux x86-64 wheel](https://files.pythonhosted.org/packages/8c/3d/1e1db36cfd41f895d266b103df00ca5b3cbe965184df824dec5c08c6b803/numpy-2.2.6-cp312-cp312-manylinux_2_17_x86_64.manylinux2014_x86_64.whl) |
| Open Babel 3.1.1 bindings | Keep the wheel as downloaded. The installer installs it into the same Python environment as NumPy. [Download openbabel-wheel 3.1.1.23 for CPython 3.12 Linux x86-64](https://files.pythonhosted.org/packages/9a/a9/3e60dc173672ae40172a1f0c49fc42906d7587503f1f3acce4bd5b0cac7d/openbabel_wheel-3.1.1.23-cp312-cp312-manylinux2014_x86_64.manylinux_2_17_x86_64.whl) |

Author sites may list only newer builds of Molclus or Multiwfn. If the specified version is unavailable, request it from the author or your cluster's software support team, or use a copy authorized for this center from your own archive.

The bundled Shermo executable comes from the author's `Shermo_2.6.2.zip` (upstream ZIP SHA-256 `b710b468056a5472087fdd1ff0de8b2812e1de4eb2c7364ea6c944f28a829224`). The executable fingerprint appears below. [Original upstream archive](http://sobereva.com/soft/shermo/Shermo_2.6.2.zip) · [Bundled license](vendor/shermo-2.6.2-linux-x86_64/LICENSE.txt)

### Reuse an authorized older package

**On the same cluster.** If you already have an authorized older installer, place its inner `packages/native.tar.gz` in the new `dependencies/` directory. The installer selects xTB, Molclus and Multiwfn from it and uses the Shermo executable included with this release. Keep the full historical archive on its original machine.

**Moving to another center.** First confirm your permission to use the software there. On the original Linux machine, open the unpacked older NEFlow package directory containing `packages/native.tar.gz`. Run these commands to create a fresh folder containing only the named programs, parameters and notices from the reference package layout.

```bash
staging=$(mktemp -d) &&
tar -xzf packages/native.tar.gz -C "$staging" -- \
  xtb/bin/xtb xtb/COPYING xtb/COPYING.LESSER \
  xtb/share/xtb/.param_gfnff.xtb xtb/share/xtb/config_env.bash xtb/share/xtb/config_env.csh \
  xtb/share/xtb/param_gfn0-xtb.txt xtb/share/xtb/param_gfn1-xtb.txt \
  xtb/share/xtb/param_gfn1-si-xtb.txt xtb/share/xtb/param_gfn2-xtb.txt \
  xtb/share/xtb/param_ipea-xtb.txt \
  molclus/molclus molclus/isostat molclus/gentor/gentor molclus/LICENSE.txt \
  multiwfn/Multiwfn_noGUI multiwfn/settings.ini multiwfn/LICENSE.txt \
  'multiwfn/How to cite Multiwfn.pdf' &&
printf 'Copy the three software folders from %s\n' "$staging"
```

When the last line prints the staging path, transfer the three extracted folders (`xtb`, `molclus`, `multiwfn`) into the new checkout's `dependencies/` directory using your institution's approved method. Preserve executable permissions and the directory names. Add the two wheels for an offline install. If tar reports a missing entry, check that version's file listing and use the matching authorized distribution. Keep all research inputs, molecular examples and outputs out of transfers to platforms and out of Git history.

## Reference environment

| Component and role | Reference version | Where to obtain it |
| --- | --- | --- |
| Python interpreter | CPython 3.12.9 | Use a site installation or an environment with this interpreter. [Python 3.12.9](https://www.python.org/downloads/release/python-3129/) |
| NumPy, numerical operations | 2.2.6 | Install into the Python environment used by NEFlow. [NumPy release files](https://pypi.org/project/numpy/2.2.6/#files) |
| Open Babel, structure input and atom/bond perception | Open Babel 3.1.1, packaged as **openbabel-wheel 3.1.1.23** | Install the Python wheel in the same environment. The fourth version field identifies the wheel build. A standalone `obabel` executable alone does not supply the Python bindings. [Wheel release files](https://pypi.org/project/openbabel-wheel/3.1.1.23/#files) · [Wheel build source](https://github.com/njzjz/openbabel-wheel/tree/v3.1.1.23) |
| xTB, dynamics and semiempirical optimizations | **6.7.1, commit `edcfbbe`** | Use the matching executable and its parameter data or build the identified commit. The upstream release tag `v6.7.1` points to `26b2801`. Record which revision you used. [Reference commit](https://github.com/grimme-lab/xtb/commit/edcfbbe) · [Release tag](https://github.com/grimme-lab/xtb/releases/tag/v6.7.1) |
| Molclus, including gentor and isostat, for conformer generation and comparison | **Molclus 1.14** distribution, including its isostat and the **2022-Mar-21** native gentor update | Obtain the Linux distribution from its author. Keep the utilities from that distribution together and retain its notices. [Molclus author site](http://www.keinsci.com/research/molclus.html) |
| Shermo, thermochemistry | **2.6.2** | Bundled Linux x86-64 executable. NEFlow generates a separate `settings.ini` for each thermochemistry job. [Shermo license](vendor/shermo-2.6.2-linux-x86_64/LICENSE.txt) |
| Multiwfn, spectrum processing | **Linux 64-bit noGUI, build dated 2026.10.18** | Check the update date and executable digest. The development download changes over time. If the matching build is unavailable, use an authorized site archive or ask the author about historical availability. [Multiwfn author site](http://sobereva.com/multiwfn/) |
| Gaussian, electronic structure and molecular properties | **Gaussian 16**, site-supplied revision | Request access through your institution or licensed cluster provider. Obtain the exact revision from the Gaussian output header. Configure the executable, module or profile according to the installation instructions. [Gaussian](https://gaussian.com/) · [Vendor citation](https://gaussian.com/citation/) |
| Slurm, batch scheduling | Site-supplied | Use the client and accounting tools provided by the cluster. Record the local Slurm version and partition when documenting the environment. [Slurm documentation](https://slurm.schedmd.com/documentation.html) |

The original relocatable Python environment was packaged with conda-pack 0.8.1. The source installer instead creates a virtual environment with the two pinned scientific wheels. The reference environment uses NEFlow's native Gaussian log parser. An optional coordinate fallback in the source recognizes cclib if available. The reference environment omits that optional package. [conda-pack 0.8.1](https://pypi.org/project/conda-pack/0.8.1/)

## Verifying the downloads

The following SHA-256 digests identify the **unpacked Linux x86-64 executables** in the reference distribution. Check the executable itself with `sha256sum /path/to/executable`. An archive, a locally compiled executable or another build for the same version can have a different digest. Keep any parameter and settings files required by the tool together with that installation.

| Program | SHA-256 of the executable |
| --- | --- |
| xTB | `debf27a9e0fa4bfb5ca75aafe4b90d8211f08ec2f4a482f375a4987212eaa12a` |
| Molclus | `a27724c2b9181b4ffa0e71062fcd49f441f24aa84dd6d9dcc4f5c896b9c563ec` |
| isostat | `1605925c66bcbe8ea555b2c66d1d013744547e8c7fbd95c3e4eaf2a535d2bd28` |
| gentor | `6f4988a5fc5caaf2ec3c7e84819c3b1396115f26f7ac874fc1bef505fab11d93` |
| Shermo | `89f5c726a903597d73e832f9bccaab75ad6249bc22b47a6e8eeaf3f983c21da3` |
| Multiwfn_noGUI | `d8e7a4bc17bd3a738853c59233bad68b0d8e95e3e40ea48c570950e104d911ba` |

For CPython 3.12 on Linux x86-64, PyPI publishes the following SHA-256 values for the **wheel files**. They apply to these exact filenames. [NumPy files](https://pypi.org/project/numpy/2.2.6/#files) · [Open Babel wheel files](https://pypi.org/project/openbabel-wheel/3.1.1.23/#files)

| Wheel filename | SHA-256 of the wheel |
| --- | --- |
| `numpy-2.2.6-cp312-cp312-manylinux_2_17_x86_64.manylinux2014_x86_64.whl` | `fd83c01228a688733f1ded5201c678f0c53ecc1006ffbc404db9f7a899ac6249` |
| `openbabel_wheel-3.1.1.23-cp312-cp312-manylinux2014_x86_64.manylinux_2_17_x86_64.whl` | `39340af4da11cafabb95542fd110e7ff120e3af085e4e48aa2b8e69cc49b807b` |

Alternatively, on an internet-connected Linux x86-64 machine with CPython 3.12, pip can download and verify the two wheels in one step. Run this from the NEFlow source directory.

```bash
python3.12 -m pip download --require-hashes --only-binary=:all: --no-deps -r requirements.txt --dest dependencies
```

Copy the two wheels together to the cluster's `dependencies/` directory using your site's usual transfer method. You can keep a separate wheel directory and pass its absolute path with `--wheelhouse`. Preserve an installation record with the source, version, edition, checksum and any local build options for each external program.

## Distribution terms

* **NEFlow and Open Babel.** NEFlow source is licensed under GNU GPL version 2 only. The Open Babel Python wheel is distributed separately by its maintainer under the Open Babel GPL version 2 terms. Installing the pinned binding does not require a separate configuration of the `obabel` command. If you redistribute GPL-covered binaries, retain the copyright and license notices and satisfy GPL v2 section 3 for the complete corresponding source of the binaries you actually distribute. An upstream homepage alone does not satisfy that requirement. [NEFlow license](LICENSE) · [Wheel license at the pinned release](https://github.com/njzjz/openbabel-wheel/blob/v3.1.1.23/LICENSE) · [GPL version 2](https://www.gnu.org/licenses/old-licenses/gpl-2.0.html)
* **Python, NumPy and xTB.** Python provides the PSF License and notices for incorporated software. NumPy is BSD-3-Clause and its wheels contain libraries with their own notices. xTB uses LGPL-3.0-or-later and provides additional license texts for its distribution. Keep each distribution's notices with any copy you provide. [Python licenses](https://docs.python.org/3.12/license.html) · [NumPy licenses](https://github.com/numpy/numpy/blob/v2.2.6/LICENSE.txt) · [xTB license](https://github.com/grimme-lab/xtb#license)
* **Molclus, gentor and isostat.** The notice in the reference distribution specifies how to cite Molclus. It provides no explicit redistribution grant. Readers obtain these programs from the author or use an authorized institutional installation. [Molclus author site](http://www.keinsci.com/research/molclus.html)
* **Shermo.** The installer includes the author's unmodified Linux executable as a free, separate component. Shermo retains its own license. Cite Tian Lu and Qinxue Chen in the main text of articles using Shermo or in the output of software using it, as specified in the accompanying notice. The notice requires author consent to sell a modified version. [Bundled original license](vendor/shermo-2.6.2-linux-x86_64/LICENSE.txt) · [Shermo paper](https://doi.org/10.1016/j.comptc.2021.113249)
* **Multiwfn.** Obtain the program under its author's terms. The reference version's notice permits free use and distribution, requires attribution and calls for prior author consent to sell a modified version. [Multiwfn](http://sobereva.com/multiwfn/)
* **Gaussian.** Access and installation are governed by the institution's Gaussian license. The institution supplies its licensed installation. [Gaussian licensing](https://gaussian.com/pricing/)

## What to cite in a paper

Identify NEFlow **1.5.2** alongside the programs and methods that produced the reported results. Use the actual electronic-structure methods, bases, solvation models and software revisions from the calculation records. For a particular workflow, the following references apply when the component was used.

| Component | Citation |
| --- | --- |
| Open Babel | O'Boyle et al., *Journal of Cheminformatics* **3**, 33 (2011). [Open Babel](https://doi.org/10.1186/1758-2946-3-33) |
| NumPy | Harris et al., *Nature* **585**, 357–362 (2020). [Array programming with NumPy](https://doi.org/10.1038/s41586-020-2649-2) |
| xTB | Identify the program build. For GFN0-xTB cite Pracht, Caldeweyher, Ehlert and Grimme (2019). For GFN2-xTB cite Bannwarth, Ehlert and Grimme, *J. Chem. Theory Comput.* **15**, 1652–1671 (2019). [GFN0-xTB](https://doi.org/10.26434/chemrxiv.8326202.v1) · [GFN2-xTB](https://doi.org/10.1021/acs.jctc.8b01176) |
| Molclus, gentor, isostat | Cite Tian Lu, *Molclus program*, version 1.14, with its website and your actual access date. Check the author page for updated citation instructions. [Molclus](http://www.keinsci.com/research/molclus.html) |
| Shermo | Tian Lu and Qinxue Chen, “Shermo: A general code for calculating molecular thermochemistry properties,” *Computational and Theoretical Chemistry* **1200**, 113249 (2021). The author's notice asks for attribution in the article's main text or the software output. [Published article](https://www.sciencedirect.com/science/article/pii/S2210271X21001080) |
| Multiwfn | Cite both Lu and Chen, *J. Comput. Chem.* **33**, 580–592 (2012), and Lu, *J. Chem. Phys.* **161**, 082503 (2024), in the article's main text as requested in the version's notice. [2012 paper](https://doi.org/10.1002/jcc.22885) · [2024 paper](https://doi.org/10.1063/5.0216272) |
| Gaussian | Follow the vendor's Gaussian 16 citation for the revision printed by the licensed installation, including its specified author list. [Gaussian citation](https://gaussian.com/citation/) |
