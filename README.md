# BioFinder
DNA Barcode Identification by Sequence Similarity • Introduction to Bioinformatics • Project 10

Compare bird COI barcodes locally. The browser displays five candidates, similarity, edit counts, a global alignment and a decision. Photos only illustrate species.

## Full evaluation
1,348 queries × 1,270 references. Rankings are computed before joining expected labels.

| Query group | Top 1 | Top 5 | Accepted | Correct among accepted |
|---|---:|---:|---:|---:|
| All | 1321/1348 | 1348/1348 | 1234 | 1231 |
| Different from all references | 972/992 | 992/992 | 898 | 897 |
| Exact reference copy | 349/356 | 356/356 | 336 | 334 |

64 uncertain and 50 unknown calls. See Q0163, Q0444 and Q1271 for accepted errors.

## Screenshots from the Windows demo before the layout update
![Five candidates for Q0009](docs/ranking.png)
![Q0374 alignment](docs/alignment.png)

## Windows and VS Code
Install Python 3.10 or later and extract the entire archive. Open the folder containing app.py. Double-click run.bat or use the VS Code terminal.

    python app.py

Open http://127.0.0.1:8765 if necessary. Keep the terminal running. Stop with Ctrl+C. If App Installer appears, use the full interpreter path. On the tested PC use "C:\msys64\ucrt64\bin\python.exe" app.py in CMD. The updated launcher skips WindowsApps and supports a BIOFINDER_PYTHON override. Close any earlier instance using this port. No pip installs, API keys or GPU. Only optional source links go online.

## Walkthrough
Choose Demo (424 references) or Full (1,270). Try a sample, then Analyze DNA. In Full mode Q0009 has an exact match with a lead of only 0.153 percentage points. Inspect the alignment and the runner-up. Use the gallery to analyze a reference against itself. The matrix lab compares ACGT with AGT. History retains the last 100 results per browser origin. Export before clearing it. FASTA files may contain multiple unique IDs, up to 2,000 bases each and 4 MB per request. Keep the tab open during batches.

## Run checks and experiments
    python -m unittest -v
    python evaluate.py
    python thresholds.py
    python full_run.py

The first command runs automated tests. The next two regenerate the seed-10 simulations, real subset, tables and threshold comparison. Refresh the page afterwards. The optional last command writes results/full.csv and results/full.json for all 1,348 queries and can take tens of minutes. Reload the Experiments page after a run. The 24-query timing subset remains separate. Timing varies by machine.

## Design
- core.py parses FASTA, normalizes DNA, calculates exact bit-vector Levenshtein distance against each selected reference, ranks by 100 × (1 − distance / longer length), breaks ties by accession and traces the winner with Needleman–Wunsch. Match 0, gap and substitution −1. Below 95% gives Unknown. Otherwise a lead under 1 point gives Uncertain.
- app.py serves index.html on loopback using the Python standard library. Browser JavaScript provides navigation, charts, batch progress, gallery, theme and CSV history.
- birds/ preserves the supplied FASTA, metadata, gallery and image credits. 2,618 records include 1,270 references and 1,348 queries. 424 images. Demo files are subsets. Only evaluation and integrity checks read answers.csv.
- tests/ checks parsing, validation, distance, traceback, decisions and data integrity. results/ contains raw and aggregate experiments. docs/ contains the report, slides, guide, compliance map and team templates.
- Five technical roles cover barcode design, alignment, distance and ranking, reporting, and integration. Record actual names and contributions in the team document.

## Interpretation and sources
Similarity is not statistical confidence. A single marker can be shared across labels. Missing species and historical names limit interpretation. Exact copies and distinct sequences are reported separately. Full results cover every query. A separate 24-query sample measures application timing. Random negatives cannot calibrate rejection of closely related missing species.

Smithsonian NMNH, GenBank JQ173884–JQ176686, https://pmc.ncbi.nlm.nih.gov/articles/PMC3234427/ . See birds/README.md and records.csv. Keep birds/credits.csv with the iNaturalist images and respect individual BY, NC and SA terms. Photos are illustrations of taxa, not the sampled individuals.

Repository target https://github.com/mohamedashraf270804-lab/BioFinder-DNA-Barcode-Identification . Merge files into a working branch after reviewing file conflicts. Keep existing Git history.


## Optional accelerated benchmark
The app and default evaluation use Python only. For the included full benchmark, batch.cpp performs the same distance recurrence in 64-bit blocks on six threads. Run from a Linux terminal with GCC and OpenMP if desired.

    g++ -O3 -fopenmp batch.cpp -o /tmp/biofinder-scan
    OMP_NUM_THREADS=6 python full_run.py /tmp/biofinder-scan

The optional accelerator accepts queries through 704 bases. Python checks every winning distance and every 200th full row. The full scan excludes alignment traceback. scan_seconds measures each distance row and excludes sorting. Concurrent row times overlap. The wall time in full.json includes ranking and checks before evaluation labels are joined. The ordinary app uses the Python path and also computes traceback.
