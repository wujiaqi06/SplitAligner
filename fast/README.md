# SplitAlignerFast

**Make a gene-by-branch length table from your species tree and gene trees.**

These instructions use **Fast 0.2.0-rc.4**, distributed with **SplitAligner v2.0.0-rc.2** (prerelease).

## Run with SplitAlignerFast

Use this route to make a branch-length table from a species tree and a set of gene trees. Start with the supplied data below, then replace the three paths to run your own data.

### 1. Install

Choose the block for your computer. On **Mac**, press Command–Space, type `Terminal`, and press Return. On **Linux**, open the Terminal application. On **Windows**, use the MSYS2 UCRT64 terminal described below. Paste the whole block, then press Enter. Keep that terminal open through the example.

**Mac with an Apple M-series chip, macOS 14.4 or later**

This downloads a ready-to-run program. No compiler or R installation is needed.

```sh
mkdir splitaligner-fast
cd splitaligner-fast
curl -fL https://github.com/wujiaqi06/SplitAligner/releases/download/v2.0.0-rc.2/SplitAlignerFast-0.2.0-rc.4-macos-arm64.tar.gz -o fast.tar.gz
tar -xzf fast.tar.gz
SAF="$PWD/SplitAlignerFast-0.2.0-rc.4-macos-arm64/bin/saf"
"$SAF" --version
```

**Linux — Ubuntu or Debian**

The first two commands install the build tools and require administrator access. If these tools are already installed, start at `mkdir splitaligner-fast`. On a shared server without `sudo` access, ask the administrator for a C++17 compiler, CMake 3.16 or later, and OpenSSL development files (1.1 or later), then start at that same line. The remaining commands install Fast in your working folder.

```sh
sudo apt-get update
sudo apt-get install build-essential cmake libssl-dev curl
mkdir splitaligner-fast
cd splitaligner-fast
curl -fL https://github.com/wujiaqi06/SplitAligner/releases/download/v2.0.0-rc.2/SplitAligner-2.0.0-rc.2-source.tar.gz -o source.tar.gz
tar -xzf source.tar.gz
cd SplitAligner-2.0.0-rc.2
cmake -S fast -B build-fast -DCMAKE_BUILD_TYPE=Release
cmake --build build-fast --target saf --parallel 2
SAF="$PWD/build-fast/saf"
"$SAF" --version
```

**Intel Mac, or Mac users building from source**

Install the Xcode Command Line Tools with `xcode-select --install` and finish its installation window first. This route also needs [Homebrew](https://brew.sh/). Then run:

```sh
brew install cmake openssl@3
mkdir splitaligner-fast
cd splitaligner-fast
curl -fL https://github.com/wujiaqi06/SplitAligner/releases/download/v2.0.0-rc.2/SplitAligner-2.0.0-rc.2-source.tar.gz -o source.tar.gz
tar -xzf source.tar.gz
cd SplitAligner-2.0.0-rc.2
cmake -S fast -B build-fast -DCMAKE_BUILD_TYPE=Release -DOPENSSL_ROOT_DIR="$(brew --prefix openssl@3)"
cmake --build build-fast --target saf --parallel 2
SAF="$PWD/build-fast/saf"
"$SAF" --version
```

**Windows x64**

Install [MSYS2](https://www.msys2.org/), then open **MSYS2 UCRT64** from the Start menu. Paste the following into that terminal, not PowerShell or Command Prompt. Keep using UCRT64 when running Fast.

```sh
pacman -S --needed mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-cmake mingw-w64-ucrt-x86_64-ninja mingw-w64-ucrt-x86_64-openssl curl
mkdir splitaligner-fast
cd splitaligner-fast
curl -fL https://github.com/wujiaqi06/SplitAligner/releases/download/v2.0.0-rc.2/SplitAligner-2.0.0-rc.2-source.tar.gz -o source.tar.gz
tar -xzf source.tar.gz
cd SplitAligner-2.0.0-rc.2
cmake -S fast -B build-fast -G Ninja -DCMAKE_BUILD_TYPE=Release -DOPENSSL_ROOT_DIR="$(cygpath -m /ucrt64)"
cmake --build build-fast --target saf --parallel 2
SAF="$PWD/build-fast/saf.exe"
"$SAF" --version
```

Installation is ready when the last command prints `SplitAlignerFast 0.2.0-rc.4`. The variable `SAF` holds the program's full path. If you open a new terminal later, set `SAF` to that path again.

### 2. Run the supplied example

Paste this whole block into the same terminal. It downloads a species tree with 302 mammals and a small sample of **7 gene trees**, then runs Fast. It does not download the full gene dataset.

```sh
mkdir mammal-example
cd mammal-example
curl -fL https://raw.githubusercontent.com/wujiaqi06/SplitAligner/v2.0.0-rc.2/examples/302mammal/input/speciesTree302.nwk -o species.nwk
curl -fL https://raw.githubusercontent.com/wujiaqi06/SplitAligner/v2.0.0-rc.2/examples/302mammal/input/free_tree.examples.nwk -o genes.nwk

"$SAF" --reference species.nwk --genes genes.nwk \
  --gene-format prefix-newick --role free --scope matrix \
  --out fast-results
cut -f2,5 fast-results/genes.tsv
```

The last command should show the seven gene names, each with status **`OK`**. The results are in **`mammal-example/fast-results/`**. The main file, **`matrix.tsv`**, has **7 gene rows and 601 branch columns**, plus a header row and a first column containing gene names. Open it as a tab-separated file in a spreadsheet program, or import it into R.

| File in `fast-results/` | Use it for |
|---|---|
| **`matrix.tsv`** | Branch lengths: one gene per row, one original reference branch per column |
| `raw_states.tsv` | The reason each original branch is present or unavailable |
| `fusion_matrix.tsv` | Additional group values; this example has 100 group columns |
| `support.tsv`, `support.nwk` | Branch Support as a table and an annotated tree |
| `context.json` | The reference species and the branch definitions for the column IDs |
| `manifest.json` | The program version, run settings, and input/output checksums |

`NA` is a missing value, **not zero**. Leave it as missing when importing the table. The main table and the group table are separate; you can use `matrix.tsv` on its own.

### 3. Run your own data

Prepare two plain-text files:

- **Reference tree:** one species tree in Newick format.
- **Gene trees:** one gene per line, with a unique gene name immediately followed by its Newick tree, as in `genes.nwk` from the example. No header line.

A gene-tree file looks like this; the names and trees are replaced by your own:

```text
gene001(Human:0.1,Mouse:0.2,Dog:0.3);
gene002(Human:0.4,Mouse:0.5,Dog:0.6);
```

Species names must match the reference exactly. A gene may lack species, but must contain at least two distinct species; it must not contain extra species or duplicate tip names. Keep branch lengths in the gene trees if you want a length table. Fast reads trees you have already estimated; it does not estimate them from sequence alignments. It treats trees as unrooted.

Change **only the three quoted paths** below, then paste the whole block into the terminal where `SAF` is set. Use a new output folder name for each run. On Windows UCRT64, write `C:/my_project/...` paths with forward slashes.

```sh
REFERENCE="/path/to/my_species_tree.nwk"
GENES="/path/to/my_gene_trees.nwk"
OUTPUT="/path/to/my_new_results"

"$SAF" --reference "$REFERENCE" --genes "$GENES" \
  --gene-format prefix-newick --role free --scope matrix \
  --out "$OUTPUT"
```

Open **`matrix.tsv` in the output folder** when the command finishes. To omit the extra group table, add `--fusion-view off` to the command. The default produces that table too; no option is needed.

**Already have one tree per file?** Put them in a folder called `gene_trees`, with one Newick tree in each `gene_id.nwk` file. Use unique filenames containing letters, numbers, `_`, `-`, or `.`. Run this from the folder containing `gene_trees`:

```sh
for tree in gene_trees/*.nwk; do
    printf '%s' "$(basename "$tree" .nwk)"
    tr -d '\r\n' < "$tree"
    printf '\n'
done > combined_genes.nwk
```

Set `GENES` to the full path of `combined_genes.nwk` and run the command above. Do not put `combined_genes.nwk` inside `gene_trees`.

### Common questions

| What happened? | What to do |
|---|---|
| `saf` cannot be found | In the current terminal, set `SAF` to the full path of the installed `saf` (`saf.exe` on Windows). Keep the double quotes. |
| The input file cannot be opened | Use its full path; check the filename and keep quotes around paths with spaces. |
| A taxon is absent from the reference | Check its spelling in both files. Every gene-tree species must be in the reference. |
| The output folder already exists | Choose a new `OUTPUT` path. Do not reuse the example's result directory. |
| Can I use trees fitted to a fixed species topology? | Yes. Use the same command with `--role fixed` instead of `--role free`. This labels your input; it does not refit or change the trees. |

### Look up a branch column

Use this optional command when you need to identify columns such as `A0` or `A25`. It creates **`branch_columns.tsv`**, listing the species on each side of each branch. This step needs Python 3; Fast itself does not.

Run it from `mammal-example`, or change the path in `RESULTS` to your own output folder. On Windows UCRT64, install Python with `pacman -S --needed mingw-w64-ucrt-x86_64-python` if needed.

```sh
RESULTS="fast-results"
python3 - "$RESULTS" <<'PY'
import csv, json, pathlib, sys
folder = pathlib.Path(sys.argv[1])
with (folder / "context.json").open(encoding="utf-8") as handle:
    context = json.load(handle)
with (folder / "branch_columns.tsv").open("x", encoding="utf-8", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")
    writer.writerow(["column_id", "species_side_1", "species_side_2"])
    for axis in context["axes"]:
        bits = int(axis["split_hex"], 16)
        left = [t for i, t in enumerate(context["taxa"]) if (bits >> i) & 1]
        right = [t for i, t in enumerate(context["taxa"]) if not (bits >> i) & 1]
        writer.writerow(["A" + str(axis["id"]), ",".join(left), ",".join(right)])
print(folder / "branch_columns.tsv")
PY
```

The command keeps any existing `branch_columns.tsv`; if you already made one, open that file instead of rerunning it.

## Citation, license, and acknowledgments

Please cite Wu J. (2026), *SplitAligner: A Gene-Species Tree Reconciliation Framework Using Split-Based Branch Mapping*, [bioRxiv](https://doi.org/10.64898/2026.02.24.707838), and report the software version you used.

SplitAligner and the Fast core are MIT licensed. The license files are included with the source; OpenSSL retains its own license.

I thank Chao Zhang (张超; [@chaoszhang](https://github.com/chaoszhang)) of the School of Life Sciences, Peking University, for his technical help and for sharing his `fastSplitAligner.py` implementation.
