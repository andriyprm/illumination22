# Twenty-two illuminating directions in dimension four

[Read the note (PDF)](paper/illumination22.pdf) · [Download the pdfLaTeX source](paper/illumination22.tex)

The accompanying authorless note gives a computer-assisted argument for the following assertion. Every centrally symmetric convex body in four dimensions can be illuminated by eleven pairs of opposite directions. It can also be covered by 22 translates of the body scaled by 299999/300000.

**Origin and verification status.** OpenAI’s ChatGPT generated the argument, exposition, programs and certificates in response to prompts and discussion with Andriy Prymak. Prymak curates these materials and claims no authorship. No human verification of the argument, code or data is claimed. The checks described here are automated. They do not constitute a formal proof or peer review.

## Run both checks

On Linux use Python 3.8 or newer, GCC with C++17 support, the GMP development libraries including the C++ interface, gzip and GNU coreutils. On Debian or Ubuntu the packages are `python3 g++ libgmp-dev gzip coreutils diffutils`. [Download and extract the entire repository](https://github.com/andriyprm/illumination22/archive/refs/heads/main.zip) or clone it with Git. From the repository root run

```sh
sh verify.sh
```

The script joins the 47 binary parts in [data](data) to recover the original gzip file. It checks the SHA-256 manifest, decompresses the certificate in a temporary directory, checks its digest, compiles the C++ verifier, runs both computations and compares standard output with [expected.txt](expected.txt). Allow at least 200 MiB of free space for temporary files. It removes the temporary directory on exit. Set `JOBS=4 sh verify.sh` to use four OpenMP threads. The default uses one thread and no OpenMP. Successful execution ends with `Both exact checks passed.` No network access or optimization software is needed during verification.

## Run the checks separately

The SHA-256 digest printed in Section 7 of the paper refers to [SHA256SUMS](SHA256SUMS). This manifest describes the assembled package. The repository's top-level script reconstructs that package using the original verification script in [data/verify.sh](data/verify.sh). The additional [part checksums](data/SHA256SUMS) identify damaged or missing chunks.

The following commands reconstruct the files in a new directory, check the manifest against the paper and run each verifier separately. Run the optional examples and independent checker from that directory as well.

```sh
set -e
sh verify.sh --extract inputs
cd inputs
echo '6bc254eceb6f83dc7861b70ce89c41a8c7050047703ef02718716e15284b2771  SHA256SUMS' | sha256sum -c -
sha256sum -c SHA256SUMS
gzip -dc covers22.txt.gz > covers22.txt
sha256sum -c covers22.sha256
python3 verify_selection.py > actual.txt
g++ -O3 -std=c++17 check_cover22.cpp -lgmpxx -lgmp -o check22
./check22 covers22.txt >> actual.txt
diff -u expected.txt actual.txt
```

The C++ program writes progress to standard error. Both checkers must exit successfully and the comparison should show no differences.

* `verify_selection.py` proves Lemma 2. For each number of retained normals it prints the number of multiplicity vectors passing the sum test and the number of boxes visited, counting internal nodes. These columns total 1,323 and 52,229. All interval bounds are computed with integers. The scale is one million and the square root is rounded down by the integer square root operation. The code drops empty groups, retaining their original interval labels. In a box that cannot be excluded, it splits the widest coordinate after multiplying the width of the first coordinate by three. Closed children overlap at the splitting point. Failure to resolve a box raises an exception.
* `check_cover22.cpp` verifies Sections 4 through 6. It tests each rational record, uses exact integer homogeneous coordinates for the polytope calculation and checks coverage of all 39 ordered assignments. The columns give the grid denominator, record count, total vertices, vertices with H < 0, and edges crossing H = 0 on a direction face. The last line should read `All 278532 records and all weight assignments verified.`

## Certificate format

Each line of `covers22.txt` contains 63 decimal integers. Rows and weights use the normal order in Section 4. The program's constant R equals the paper's M = 1,000,000. Its GAP is 40, so the squared radius is 1 − 40/M.

| Columns, numbered from 1 | Contents |
| --- | --- |
| 1–4 | Grid denominator N and indices i, j, k |
| 5–7 | 1,000 times the three weights |
| 8–10 | M times the three error bounds |
| 11–19 | M times the entries of C, in row order |
| 20–63 | M times the eleven four-dimensional direction vectors, in row order |

The SHA-256 digest of the data file is `1aae3f04ddb69da18ae658788b22dccc1253fed2efa4ea579df3dc7f7a4a2458`.

## Optional independent geometric check

The separate Python implementation `check_cover22_alt.py` requires Python 3.9 or later, NumPy and SciPy. It uses a polar convex hull to propose vertex bases, then checks them with exact arithmetic and verifies completeness by closure under edges away from the origin. It checks edge crossings by rational bisection and convexity. This slower verification is optional.

```sh
python3 check_cover22_alt.py covers22.txt --workers 4
```

The geometric totals should be 278,532 records, 58,185,728 vertices, 29,619,966 vertices with H < 0 and 28,483,926 crossings. The two tree traversals count nodes differently.

## Optional numerical examples

The example program requires NumPy. The first command uses the coordinate normals of a cube. The second uses five regular simplex normals with weights 4/5. Each command returns eleven unit vectors and their opposites.

```sh
python3 directions22.py
python3 directions22.py frame.json
```

For other examples, provide a JSON file with a list of 4 to 10 unit row vectors in `normals` and corresponding positive `weights` satisfying (1). The input must already be in John position. The translation vectors in those coordinates are the returned directions divided by three. This illustration uses floating-point arithmetic and a tolerance at the table breakpoints. It plays no role in the proof.
