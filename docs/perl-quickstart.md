# Perl workflow quickstart

**For paired gene trees: the same genes estimated freely and under your species-tree topology. The result is matched final tables with full records of how every value was produced.**

If you have only one set of gene trees, start with [SplitAlignerFast](../fast/README.md) instead.

**Windows users:** go directly to [Windows (PowerShell)](#windows-powershell).

## 1. Install and check (macOS or Linux)

Open **Terminal**. You need Perl, Bash, `curl`, and `tar`; macOS has them already, and on Debian/Ubuntu `sudo apt-get install perl bash curl tar` covers any missing one. Nothing is compiled. Paste:

```sh
curl -fL https://github.com/wujiaqi06/SplitAligner/releases/download/v2.0.0-rc.3/SplitAligner-2.0.0-rc.3-source.tar.gz -o SplitAligner-source.tar.gz
tar -xzf SplitAligner-source.tar.gz
cd SplitAligner-2.0.0-rc.3
bash examples/run.sh toy
```

The run takes a few seconds and ends with `Finalize mode completed successfully.` The Perl workflow is ready. Keep this terminal open and stay in this folder. Run `pwd` to see its full path; on Mac, `open .` opens it in Finder. Save that path. In a new terminal, use `cd` followed by the saved path in double quotes to return here.

On Windows, skip the macOS/Linux blocks and use [Windows (PowerShell)](#windows-powershell) below.

## 2. Run the supplied example with the direct commands

The folder already contains the sample: a 302-species tree with 7 free and 7 fixed gene trees in `examples/302mammal/input/`. The three commands below are the complete workflow; you will reuse their exact shape for your own data. Paste the whole block, including the parentheses. It stops if a step fails and keeps your terminal in the program folder:

```sh
(
set -e
mkdir my-results
cd my-results
perl ../SplitAligner.pl --mode matrix --species ../examples/302mammal/input/speciesTree302.nwk --gene ../examples/302mammal/input/free_tree.examples.nwk --label free
perl ../SplitAligner.pl --mode matrix --species ../examples/302mammal/input/speciesTree302.nwk --gene ../examples/302mammal/input/fix_tree.examples.nwk --label fix
perl ../SplitAligner.pl --mode finalize --free free.matrix_with_fuse.txt --fix fix.matrix_with_fuse.txt --final_label final --species_tree species_tree.forSplit.nwk
)
```

Each step takes seconds and the block ends with `Finalize mode completed successfully.` In this sample, 5 of the 7 genes occur in both input files, so the final paired tables in `my-results/` contain 5 genes and 601 branch columns.

**Which file is the answer?** Open **`my-results/final.free.na_classified.txt`** as tab-separated text, setting the first (gene-name) column to **Text**: branch lengths for the shared genes, with missing-value labels. Missing labels are not zeros; leave them as they are.

| Also in the results folder | What it is for |
|---|---|
| `final.fix.na_classified.txt` | The matching table from the fixed-topology trees |
| `species_tree.branch_map.txt` | Look up which reference branch each `B` column is |
| `final.support_b.txt`, `species_tree.support_b.nwk` | Branch recovery summary and the annotated reference tree |

Keep the whole results folder and your inputs for later checking.

## 3. Run your own data

You need three plain-text files:

| Input | Contents |
|---|---|
| Your species tree | One Newick tree |
| Your free gene trees | One gene per line: unique gene name immediately followed by its Newick tree, no header |
| Your fixed gene trees | The same genes estimated under the species-tree topology, same line format |

**Unnamed trees:** restore each gene's ID from your upstream files before pairing. The same ID must refer to the same biological gene on both sides; do not number the two files independently by line order.

Example line: `gene001((Human:0.01,Chimp:0.01):0.02,Mouse:0.03);` Species names must match the species tree exactly. For each paired gene the free and fixed trees must contain the same species. Supply estimated branch lengths; only genes present in both files enter the final paired tables.

Use your complete file names, including the ending: replace all of `MY_SPECIES_TREE.nwk` with `species.tre`, for example. Copy your three files into the `SplitAligner-2.0.0-rc.3` folder with simple names containing no spaces. Then paste this block, replacing the four marked file/folder names **everywhere they appear** (`MY_NEW_RESULTS` and `MY_SPECIES_TREE.nwk` each appear twice); it is the same block as step 2 with the file names changed. Include the parentheses:

```sh
(
set -e
mkdir MY_NEW_RESULTS
cd MY_NEW_RESULTS
perl ../SplitAligner.pl --mode matrix --species ../MY_SPECIES_TREE.nwk --gene ../MY_FREE_TREES.nwk --label free
perl ../SplitAligner.pl --mode matrix --species ../MY_SPECIES_TREE.nwk --gene ../MY_FIXED_TREES.nwk --label fix
perl ../SplitAligner.pl --mode finalize --free free.matrix_with_fuse.txt --fix fix.matrix_with_fuse.txt --final_label final --species_tree species_tree.forSplit.nwk
)
```

Use a new results folder name for every run. Open `final.free.na_classified.txt` in your results folder when it completes. This table is the input for your downstream comparative analyses; those analyses are outside this program.

## Windows (PowerShell)

Install a 64-bit [Strawberry Perl](https://strawberryperl.com/) 5.40 or later. Use **PowerShell** and a short ASCII path on a local NTFS drive, such as `C:/SA`. The commands assume Strawberry Perl at `C:/Strawberry`; adjust if yours differs.

```powershell
$ErrorActionPreference = 'Stop'
New-Item -ItemType Directory -Path C:/SA -ErrorAction Stop | Out-Null
Set-Location C:/SA
Invoke-WebRequest -Uri 'https://github.com/wujiaqi06/SplitAligner/releases/download/v2.0.0-rc.3/SplitAligner-2.0.0-rc.3-source.tar.gz' -OutFile source.tar.gz
tar -xzf source.tar.gz
if ($LASTEXITCODE -ne 0) { throw 'Extraction failed; stop here.' }
Set-Location SplitAligner-2.0.0-rc.3
New-Item -ItemType Directory -Path my-results -ErrorAction Stop | Out-Null
Set-Location my-results
New-Item -ItemType Directory -Path temp | Out-Null
$env:TEMP = (Resolve-Path temp).Path
$env:TMP = $env:TEMP
$env:TMPDIR = $env:TEMP
& 'C:/Strawberry/perl/bin/perl.exe' ../SplitAligner.pl --mode matrix --species ../examples/302mammal/input/speciesTree302.nwk --gene ../examples/302mammal/input/free_tree.examples.nwk --label free
if ($LASTEXITCODE -ne 0) { throw 'Free matrix failed; read the message above.' }
& 'C:/Strawberry/perl/bin/perl.exe' ../SplitAligner.pl --mode matrix --species ../examples/302mammal/input/speciesTree302.nwk --gene ../examples/302mammal/input/fix_tree.examples.nwk --label fix
if ($LASTEXITCODE -ne 0) { throw 'Fixed matrix failed; read the message above.' }
& 'C:/Strawberry/perl/bin/perl.exe' ../SplitAligner.pl --mode finalize --free free.matrix_with_fuse.txt --fix fix.matrix_with_fuse.txt --final_label final --species_tree species_tree.forSplit.nwk
if ($LASTEXITCODE -ne 0) { throw 'Finalization failed; read the message above.' }
```

The results are in `C:/SA/SplitAligner-2.0.0-rc.3/my-results/`. The temporary-folder settings above apply to this PowerShell session only.

**Your own data on Windows:** copy your three files into `C:/SA/SplitAligner-2.0.0-rc.3/`. Replace the four marked file/folder names **everywhere they appear** (`MY_NEW_RESULTS` and `MY_SPECIES_TREE.nwk` each appear twice), using simple names without spaces. Use the complete file names, including their endings. If you installed elsewhere, also change the first folder path and the Perl executable path.

```powershell
$ErrorActionPreference = 'Stop'
Set-Location C:/SA/SplitAligner-2.0.0-rc.3
New-Item -ItemType Directory -Path MY_NEW_RESULTS -ErrorAction Stop | Out-Null
Set-Location MY_NEW_RESULTS
New-Item -ItemType Directory -Path temp | Out-Null
$env:TEMP = (Resolve-Path temp).Path
$env:TMP = $env:TEMP
$env:TMPDIR = $env:TEMP
& 'C:/Strawberry/perl/bin/perl.exe' ../SplitAligner.pl --mode matrix --species ../MY_SPECIES_TREE.nwk --gene ../MY_FREE_TREES.nwk --label free
if ($LASTEXITCODE -ne 0) { throw 'Free matrix failed; read the message above.' }
& 'C:/Strawberry/perl/bin/perl.exe' ../SplitAligner.pl --mode matrix --species ../MY_SPECIES_TREE.nwk --gene ../MY_FIXED_TREES.nwk --label fix
if ($LASTEXITCODE -ne 0) { throw 'Fixed matrix failed; read the message above.' }
& 'C:/Strawberry/perl/bin/perl.exe' ../SplitAligner.pl --mode finalize --free free.matrix_with_fuse.txt --fix fix.matrix_with_fuse.txt --final_label final --species_tree species_tree.forSplit.nwk
if ($LASTEXITCODE -ne 0) { throw 'Finalization failed; read the message above.' }
```

Open `final.free.na_classified.txt` in your new results folder. Keep that full folder and your input files.

## If something goes wrong

| What happened | What to do |
|---|---|
| `Can't open perl script "../SplitAligner.pl"` | Start in the extracted program folder and paste the whole block. It creates a results subfolder before calling `../SplitAligner.pl`. |
| A pasted command gives strange quote errors | The text passed through Word, which bends straight quotes into curly ones. Copy from this page directly, or edit only in a plain-text editor. |
| `Unknown taxon ... is absent from the species tree` | Compare that name in both files; capital letters and underscores must match exactly. |
| `File exists` | Choose a new results folder name; this also happens after a failed run. If installation stopped after creating `C:/SA`, keep it and resume at `Set-Location C:/SA`. |
| `Cannot open input path` | Check the complete filename, including its ending, and the current folder. |
| `Empty gene ID` | Add the matching biological gene IDs to both input files; see “Unnamed trees” above. |
| `Retained taxa differ between FIX and FREE` | The named gene must have the same species in its two trees. |
| `FIX does not display the restricted reference topology` | Check that the fixed input was estimated under the species-tree topology; do not substitute the free tree file. |

## Citation

How to cite, the license, and acknowledgments are on the [main page](../README.md).
