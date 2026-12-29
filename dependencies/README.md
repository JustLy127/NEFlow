# Add your Linux dependencies here

Place your authorized xTB, Molclus (with gentor and isostat) and Multiwfn noGUI distributions here on shared cluster storage. Use the listed Linux versions and keep Multiwfn together with its matching `settings.ini`. You may supply native archives or their unpacked folders. [Download guide](../THIRD_PARTY.md#downloads-for-the-interactive-installer)

**Shermo 2.6.2 is already included in NEFlow.** The installer uses the bundled executable, and NEFlow writes the NMR or ECD thermochemistry settings for each job. For offline installation, also place both pinned Linux CPython 3.12 wheel files here and leave them packed.

If you have an authorized older NEFlow installer on this cluster, its inner `packages/native.tar.gz` can supply xTB, Molclus and Multiwfn. For a move to another center, follow the extraction instructions for those three tools. [Reuse an older package](../THIRD_PARTY.md#reuse-an-authorized-older-package)

From the directory containing `install.sh`, run `bash install.sh`. The installer asks for your Slurm partition and the path to your institution's licensed Gaussian 16 executable. Keep this dependency directory at its shared location for the lifetime of the installation.

Only this guide is tracked by Git. Keep downloaded software and local installation data on your cluster.
