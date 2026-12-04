# SplitAlignerFast

**One command turns your species tree and gene trees into a table: one row per gene, one column per branch of your species tree.**

Follow the three steps on this page in order, pasting each command block as written.

## 1. Install

Open the instructions for your computer below. Complete **only that box**. Keep the same terminal window open through steps 2 and 3.

<details>
<summary><strong>Mac with an Apple M-series chip (macOS 14.4 or later)</strong></summary>


Open **Terminal** (press Command+Space, type Terminal, press Return). This downloads a ready-to-run program; nothing is compiled.

```sh
curl -fL https://github.com/wujiaqi06/SplitAligner/releases/download/v2.0.0-rc.3/SplitAlignerFast-0.2.0-rc.5-macos-arm64.tar.gz -o SplitAlignerFast.tar.gz
tar -xzf SplitAlignerFast.tar.gz
cd SplitAlignerFast-0.2.0-rc.5-macos-arm64
./bin/splitalignerfast --version
```

Installation is ready when the last command prints a line starting with `SplitAlignerFast 0.2.0-rc.5`.

</details>

<details>
<summary><strong>Linux (Ubuntu or Debian)</strong></summary>


Open a terminal. The first two commands need administrator access. On a shared computer without it, ask your administrator for a C++17 compiler, CMake 3.16 or later, GNU make, and OpenSSL development files, then continue from the `curl` line.

```sh
sudo apt-get update
sudo apt-get install -y build-essential cmake libssl-dev curl
```

Wait for installation to finish, then paste:

```sh
curl -fL https://github.com/wujiaqi06/SplitAligner/releases/download/v2.0.0-rc.3/SplitAligner-2.0.0-rc.3-source.tar.gz -o SplitAligner-source.tar.gz
tar -xzf SplitAligner-source.tar.gz
cd SplitAligner-2.0.0-rc.3
make
```

The first build takes a few minutes. Installation is ready when you see `Fast is ready:` followed by the program path.

</details>

<details>
<summary><strong>Mac with an Intel chip, or building from source on any Mac</strong></summary>


Open **Terminal**. Run `xcode-select --install` and finish its installation window, install [Homebrew](https://brew.sh/), then:

```sh
brew install cmake openssl@3
curl -fL https://github.com/wujiaqi06/SplitAligner/releases/download/v2.0.0-rc.3/SplitAligner-2.0.0-rc.3-source.tar.gz -o SplitAligner-source.tar.gz
tar -xzf SplitAligner-source.tar.gz
cd SplitAligner-2.0.0-rc.3
make
```

The first build takes a few minutes. Installation is ready when you see `Fast is ready:` followed by the program path.

</details>

<details>
<summary><strong>Windows</strong></summary>


Install [MSYS2](https://www.msys2.org/), then open **MSYS2 UCRT64** from the Start menu. Paste commands into that terminal, not into PowerShell or Command Prompt, and keep using it for steps 2 and 3.

```sh
pacman -S --needed mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-cmake mingw-w64-ucrt-x86_64-ninja mingw-w64-ucrt-x86_64-openssl make curl
```

Answer the package manager's questions and wait until it finishes. Then paste:

```sh
curl -fL https://github.com/wujiaqi06/SplitAligner/releases/download/v2.0.0-rc.3/SplitAligner-2.0.0-rc.3-source.tar.gz -o SplitAligner-source.tar.gz
tar -xzf SplitAligner-source.tar.gz
cd SplitAligner-2.0.0-rc.3
make
```

The first build takes a few minutes. Installation is ready when you see `Fast is ready:` followed by the program path. On Windows the program file is `splitalignerfast.exe`; in the UCRT64 terminal you can write `./bin/splitalignerfast` without `.exe`, as on this page.

</details>

All routes leave you inside the program folder. To see where it is, run `pwd` and save the printed full path. To open this folder as a window, run `open .` on Mac or `explorer .` in Windows UCRT64; on Linux use the path printed by `pwd` in your file manager.

If you return in a new terminal, type `cd`, a space, then that full path in double quotes, and press Enter. For example, if `pwd` printed `/home/alex/SplitAligner-2.0.0-rc.3`, use `cd "/home/alex/SplitAligner-2.0.0-rc.3"`. Use your saved path, not Alex's.

## 2. Run the supplied example

Stay in the folder from step 1. It already contains a published sample: a species tree with 302 mammals and 7 gene trees, in `examples/302mammal/input/`. Paste both lines:

```sh
./bin/splitalignerfast --reference examples/302mammal/input/speciesTree302.nwk --genes examples/302mammal/input/free_tree.examples.nwk --gene-format prefix-newick --role free --scope matrix --out my-first-results
cut -f2,5 my-first-results/genes.tsv
```

The computation finishes in a few seconds. The second command lists the seven gene names, each marked `OK`.

Your table is **`my-first-results/matrix.tsv`**: 7 gene rows and 601 branch columns, plus a header row and a first column of gene names. Open it as tab-separated text in a spreadsheet program, setting the first (gene-name) column to **Text**, or read it into R.

`NA` means that branch could not be measured in that gene. It is not zero; leave it as `NA`.

## 3. Run your own data

You need two plain-text files:

- **Your species tree:** one Newick tree.
- **Your gene trees:** one gene per line, with a unique gene name immediately followed by its Newick tree, and no header line. Example line: `gene001(Human:0.1,Mouse:0.2,Dog:0.3);`

Species names must match the species tree exactly. A gene may lack some species but needs at least two; it must not contain species absent from the species tree, or duplicate names. Keep the estimated branch lengths in your gene trees. Fast reads trees you have already estimated; it does not estimate trees from sequences. Trees are treated as unrooted.

Copy your two files into the folder from step 1, using simple file names with no spaces (for example, `my_species.nwk`). Then paste the command below, replacing **only the three marked file/folder names** with your complete names, including the file ending. For example, replace all of `MY_SPECIES_TREE.nwk` with `species.tre`; `.nwk`, `.tre` and `.txt` endings all work. Do not change the options.

```sh
./bin/splitalignerfast --reference MY_SPECIES_TREE.nwk --genes MY_GENE_TREES.nwk --gene-format prefix-newick --role free --scope matrix --out MY_NEW_RESULTS
```

Use a new output folder name for every run. When the command finishes, open `matrix.tsv` inside your output folder. This table is the input for your downstream comparative analyses; those analyses are outside this program.

<details>
<summary>My gene trees have no gene names</summary>

If your file contains exactly one unnamed Newick tree per nonempty line, this adds temporary names `gene1`, `gene2`, etc. Replace `my_trees.nwk` with your input file name; the new file is `my_gene_trees.nwk`. Keep the input and line order so the generated names remain traceable.

```sh
awk 'NF {print "gene" ++n $0}' my_trees.nwk > my_gene_trees.nwk
```

Use `my_gene_trees.nwk` after `--genes`. Keep your real gene names instead if you have them. Do not number separate free/fixed files independently for the paired Perl workflow; both sides need matching biological gene IDs.

</details>

<details>
<summary>My gene trees are in separate files</summary>

Put the files in a folder named `gene_trees` inside the working folder, one Newick tree in each `gene_id.nwk` file. Use unique names containing only letters, digits, `_`, `-`, or `.`. The folder must contain at least one `.nwk` file. Then run this single line and use `combined_genes.nwk` as your gene-tree file:

```sh
for tree in gene_trees/*.nwk; do printf '%s' "$(basename "$tree" .nwk)"; tr -d '\r\n' < "$tree"; printf '\n'; done > combined_genes.nwk
```

If your files end in `.treefile`, change `.nwk` to `.treefile` in **both places** in the command. Keep `combined_genes.nwk` outside `gene_trees`.

</details>

**Gene trees estimated under your species-tree topology?** Use the same command with `--role fixed` instead of `--role free`. This labels your input; it does not refit the trees.

## If something goes wrong

| What happened | What to do |
|---|---|
| `./bin/splitalignerfast: No such file or directory` | Check that you are inside the folder from step 1. Source-build users must finish `make` successfully; download users must finish extraction. |
| A pasted command gives strange quote errors | The text passed through Word, which bends straight quotes into curly ones. Copy commands from this page directly, or edit them only in a plain-text editor (Notepad, or TextEdit in plain-text mode). |
| `open: ...` | Check the file name's spelling and that the file is in the working folder. |
| `unknown taxon: ...` | Compare that name in both files; capital letters and underscores must match exactly. |
| `output already exists` | Choose a new name after `--out`. |
| `invalid gene ID` | Each tree needs a gene name; see “My gene trees have no gene names” above. |
| `invalid token order or duplicate length` | Check Newick syntax; unquoted spaces in species names can cause this. Use matching names such as `Homo_sapiens` in both inputs. |
| An older guide mentions `saf` | `saf` is this program's former name; those commands still work. |

<details>
<summary>Other output files and options</summary>

| File | Contents |
|---|---|
| `matrix.tsv` | Original-branch length table; start here |
| `fusion_matrix.tsv`, `fusion_cells.jsonl` | Extra group values and their sources |
| `support.tsv`, `support.nwk` | Branch Support table and annotated tree |
| `context.json`, `raw_states.tsv`, `genes.tsv` | Column definitions, per-gene branch states and processing status |
| `manifest.json` | Version, settings and checksums; keep the full result folder |

The sample has 100 extra group columns. To omit the group matrix, add `--fusion-view off` to your command. For direct observations only in that matrix, use `--fusion-view direct`; the default is `whole`. Detailed definitions are in the [output reference](docs/OUTPUT.md).

Source-build users can run `make example` for a repeatable installation check or `make test` for developer tests (requires Python 3). Neither command is needed for the Mac binary download.

</details>

<details>
<summary>Look up a branch column (optional; requires Python 3)</summary>


Use this when you need to know which branch a column such as `A0` or `A25` represents. It needs Python 3 (on Windows UCRT64, first run `pacman -S --needed mingw-w64-ucrt-x86_64-python`). Change `my-first-results` to your own output folder when needed:

```sh
python3 - my-first-results <<'PY'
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

It writes `branch_columns.tsv`, listing the species on each side of every branch. If the file already exists, open it instead of rerunning.

</details>

## Citation

How to cite, the license, and acknowledgments are on the [main page](../README.md).
