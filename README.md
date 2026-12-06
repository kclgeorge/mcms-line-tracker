# MCMS mouse line refresh tracker

Reads an MCMS "All Animals" export and produces:

- **`Mouse_line_tracker_<date>.xlsx`**: line status (green/amber/red), live mice, possible pairings, matings since 2022, all mice since 2022, and a "How to read this" sheet.
- **`Mouse_line_pedigrees_<date>.pdf`**: one breeding tree per line, coloured by drift generations.

Files in this repository:

| File | What it is |
|---|---|
| `mouse_line_tracker.py` | The script |
| `environment.yml` | Packages for the conda environment |
| `requirements.txt` | The same packages for plain `pip` (Graphviz must then be installed separately) |
| `tests/` | Automated tests on a made-up pedigree with known answers |
| `README.md` | These instructions |

> **Data protection:** never commit MCMS exports or the generated reports. `.gitignore` already blocks `*.csv`, `*.xlsx`, `*.pdf` and the `results/` folder.

---

## 0. Get the code

With git:

```bash
git clone https://github.com/kclgeorge/mcms-line-tracker.git
cd mcms-line-tracker
```

Without git: on the GitHub page click **Code → Download ZIP** and unzip it.

To update later: `git pull` inside the folder.

---

## 1. Download the data from MCMS

1. Log on to **MCMS**.
2. Go to the **Reports** tab.
3. Run the **"All Animals"** report.
4. Filter **Colony Manager = your name**.
5. Click **Run live**.
6. **Download to file** (CSV). The file will be called something like `download_RepAllMice_061226.csv`.

Save the CSV in the same folder as `mouse_line_tracker.py` (or note where it is).

> **Tip:** the tracker can only trace ancestors that are in the export. Parents from colonies you don't manage (for example another group's line) show as "not in export", and the drift and F values for their descendants are minimums. If you can, also include any colonies your breeders came from.

---

## 2. One-time setup: create a conda environment

A separate conda environment keeps these packages away from your other Python work.

If you don't have conda, install **Miniconda** first: <https://docs.conda.io/en/latest/miniconda.html>

Open a terminal (Mac/Linux) or **Anaconda Prompt** (Windows), then go to the folder with these files:

```bash
cd path/to/mouse_tracker_folder
```

Create the environment from the included file (this installs Python, pandas, numpy, openpyxl, pypdf and Graphviz):

```bash
conda env create -f environment.yml
```

If you'd rather type it out instead of using the file:

```bash
conda create -n mouse-tracker -c conda-forge python=3.11 pandas numpy openpyxl pypdf graphviz
```

Check it worked:

```bash
conda activate mouse-tracker
python -c "import pandas, numpy, openpyxl; print('packages OK')"
dot -V
```

`dot -V` should print a Graphviz version. If it doesn't, the script still makes the Excel file but skips the pedigree trees.

You only do this section once.

---

## 3. Run the tracker (each time you have a new export)

```bash
conda activate mouse-tracker
cd path/to/mouse_tracker_folder
python mouse_line_tracker.py download_RepAllMice_061226.csv results
```

- First argument: the CSV you downloaded from MCMS.
- Second argument (optional): the folder to write the outputs to. It is created if it doesn't exist. If you leave it out, outputs go in the current folder.

It takes a few seconds. When it finishes it prints a summary table in the terminal and writes:

```
results/
  Mouse_line_tracker_<today's date>.xlsx
  Mouse_line_pedigrees_<today's date>.pdf
  trees/            (individual tree images per line: .pdf, .png, .dot)
```

When you're done:

```bash
conda deactivate
```

**Windows paths:** if a file or folder name has spaces, put it in quotes, e.g.
`python mouse_line_tracker.py "C:\Users\me\Downloads\download_RepAllMice_061226.csv" results`

---

## 4. Settings

Open `mouse_line_tracker.py` in any text editor; the settings are near the top:

```python
START_DATE = "2022-01-01"                            # report mice born on/after this date
EXCLUDE_COLONIES = {"xxxx"}                          # exclude your non-transgenic stock colonies
DRIFT_AMBER, DRIFT_RED = 5, 10                       # JAX: refresh every 5-10 generations
F_AMBER, F_RED = 0.375, 0.5                          # F after 2 / 3 generations of full-sib mating
```

- Add any other non-transgenic stock colonies to `EXCLUDE_COLONIES`. They are still used for tracing ancestry, just not reported as lines.
- The thresholds can also be changed after the fact in the yellow cells on the **Line summary** sheet of the Excel file; status and colours update automatically.

---

## 5. What the numbers mean (short version)

- **Drift generations:** average number of in-colony breeding generations since fresh wild-type stock. A fresh WT import scores 0; pups score 1 + the average of their parents. Breeding within the line adds about 1 per generation; each backcross to fresh WT roughly halves it (10 → 6 → 4 → 3). Amber at 5, red at 10, following Jackson Laboratory advice to refresh every 5–10 generations.
- **F (inbreeding coefficient):** probability that both copies of a gene come from the same recorded ancestor. Full sibs or parent × offspring give pups F = 0.25; repeated sib mating pushes it to 0.375, 0.5 and beyond. These thresholds are a judgement call, not a published standard.
- **Max F / Max drift gens:** the highest value among a line's live mice (or its most recent litters if none are alive), excluding fresh WT imports. One mouse crossing a threshold turns the line amber or red.

Full explanations are on the **How to read this** sheet in the Excel file.

---

## Testing

The tests build a small made-up pedigree where the right answers can be worked out by hand (for example F = 0.25, 0.375, 0.5 after one, two and three generations of sib mating; drift 10 → 6 → 4 → 3 over three backcrosses), check the kinship calculation against an independent method, and run the whole script end to end. No real colony data is used.

```bash
conda activate mouse-tracker
pytest -v
```

They also run automatically on GitHub (the **Actions** tab) every time code is pushed.

---

## Troubleshooting

| Problem | Fix |
|---|---|
| `conda: command not found` | Install Miniconda, or on Windows use **Anaconda Prompt** rather than the normal Command Prompt. |
| `ModuleNotFoundError` | You forgot `conda activate mouse-tracker`. |
| `Graphviz 'dot' not found - skipping pedigree trees` | Run `conda install -n mouse-tracker -c conda-forge graphviz`, then try again. |
| `KeyError` mentioning a column name | MCMS changed the export columns. The script needs: Animal Name, Birth Date, Arrival Date, Created Date, Sex, Life Status, Fate, Genotype, Father Name, Mother Name, Colony Prefix, Colony Name, Genetic Background, Current Mating, Cage. |
| Excel says the file is in use | Close the previous report in Excel before rerunning (outputs with the same date overwrite each other). |
