# LiteRed2/RNL dependency

The calculation requires LiteRed2/RNL, which is deliberately not redistributed with Tau2EMatch. Obtain the dependency directly from its authors under the applicable upstream terms. This directory provides only the pinned version record and instructions for a local installation.

- Repository: [rnlg/LiteRed2](https://github.com/rnlg/LiteRed2).
- Commit: `f02953115f0433d80318a92f3bc0b56a9bf51ce9`.
- Required entry point and RNL files: [manifest.json](rnlg-LiteRed2-f029531/manifest.json). Paths in that record are relative to `rnlg-LiteRed2-f029531/`.

## Obtain and place the sources

Run from the Tau2EMatch root, the directory containing `script/`, `crosscheck/` and `numer_out/`. The commands require Git and Python and work in PowerShell and Unix shells. Use an unused sibling directory for the upstream checkout.

```text
git clone https://github.com/rnlg/LiteRed2.git ../LiteRed2-source
git -C ../LiteRed2-source checkout --detach f02953115f0433d80318a92f3bc0b56a9bf51ce9
git -C ../LiteRed2-source rev-parse HEAD
python -c "import shutil; shutil.copytree('../LiteRed2-source/Source', 'script/three_loop_tau_edm/vendor/rnlg-LiteRed2-f029531/Source', dirs_exist_ok=True)"
```

The printed commit must equal the value above. Copy the complete upstream `Source/` directory, including its `RNL/` subdirectory. The local layout must contain:

```text
script/three_loop_tau_edm/vendor/rnlg-LiteRed2-f029531/
  manifest.json
  Source/
    LiteRed2026.m
    RNL/
      LinearFunctions.m
      Numbers.m
      Types.m
      Vectors.m
```

Keep the source filenames and subdirectories intact. The existing Wolfram scripts load this path directly. `BMHV_LITERED_SOURCE` is supported by some entry points, but does not replace this local installation for the full workflow.

## Checks and distribution

After installing the dependency, run `python -B script/reproduce.py --check` from the calculation root. This validates source and recipe paths; running the relevant calculation stages is required to check mathematical results. Generated calculation outputs remain in the locations declared by the recipe.

The local `Source/` installation is ignored by Git and is not included in this source distribution. Obtain it directly from the upstream repository under the author's applicable terms. A repository link and commit identify the dependency; they do not grant redistribution permission.
