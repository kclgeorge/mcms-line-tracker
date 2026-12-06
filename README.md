# MCMS mouse line refresh tracker

## Summary

Transgenic mouse lines kept by breeding within the colony slowly drift away from their background strain. New spontaneous mutations arise and become fixed, and close matings (such as brother × sister) concentrate them. The standard remedy is to "refresh" a line by backcrossing it to fresh wild-type stock every 5–10 generations (Jackson Laboratory guidance). This tool tells you **which lines are due for a refresh and which breeding pairs to use in the meantime.**

**What it does:**

1. **Finds your data:** picks up the newest MCMS "All Animals" export (CSV) in its folder.
2. **Builds the pedigree:** links every mouse to its sire and dam, across all years and all colonies, so crosses between lines are traced correctly.
3. **Recognises stock colonies:** colonies where every animal is wild type (e.g. a C57BL/6J breeding colony) are used for ancestry but not reported as lines. Wild-type animals with no recorded parents count as fresh stock.
4. **Scores every mouse:**
   - **Drift generations:** how many generations of in-colony breeding its genome has been through since fresh wild-type stock. Each generation within the line adds about 1; each backcross to fresh WT roughly halves it.
   - **Inbreeding coefficient (F):** how closely related its parents were (0.25 for one brother × sister mating, rising with repeated close matings).
   - **Generations since last backcross:** a simple count that resets when fresh WT is used.
5. **Rates each line** green, amber or red from its live mice, using thresholds you can change (default: amber at 5 drift generations, red at 10).
6. **Suggests pairings:** for every live male × female within a line, predicts the pups' drift and F, flags siblings and parent × offspring pairs, and ranks the safest first.
7. **Writes the reports:**
   - **`Mouse_line_tracker_<date>.xlsx`**: line status and recommended action, live mice, possible pairings, all matings (fresh-WT crosses highlighted), all mice, and a "How to read this" sheet.
   - **`Mouse_line_pedigrees_<date>.pdf`**: one breeding tree per line, coloured by drift generations.

**Limits:** it can only see what MCMS records. Ancestors missing from the export (for example from another group's colony) or animals with no recorded parents end the trace there, so scores for their descendants are minimums. The tool does not detect actual mutations; it estimates the risk from the breeding history.

**Quick start:** download the MCMS export into this folder, then run `python mouse_line_tracker.py`. Full setup instructions are below.

---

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

**Save the CSV in the same folder as `mouse_line_tracker.py`.** The tracker finds it by itself, so you never need to type its name. Old exports can stay in the folder: it uses the newest file whose name contains `RepAllMice` (or, if there is none, the newest `.csv`).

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
python mouse_line_tracker.py
```

That's it. It prints which CSV it is using (e.g. `Using download_RepAllMice_061226.csv`), which colonies it treated as stock, and a summary table, then writes:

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

**Optional extras** (add after `python mouse_line_tracker.py`):

| Option | Example | What it does |
|---|---|---|
| a file name | `python mouse_line_tracker.py old_export.csv` | Use a specific CSV instead of the newest one |
| `--since` | `--since 2022-01-01` | Only report mice born on or after this date (ancestors before it are still traced) |
| `--exclude` | `--exclude CHRN NADV` | Leave these colony prefixes out of the report |
| `--out` | `--out reports_dec` | Write to a different folder (default `results`) |

**Windows paths:** if a file or folder name has spaces, put it in quotes, e.g.
`python mouse_line_tracker.py "C:\Users\me\Downloads\download_RepAllMice_061226.csv"`

---

## 4. Settings

**Stock colonies are detected automatically.** Any colony in which every animal is wild type (for example a C57BL/6J or CD-1 breeding colony) is not reported as a line, but its animals are still used to trace ancestry and count as fresh wild-type stock. The colonies it treated this way are listed in the terminal and at the top of the **Line summary** sheet. To leave out anything else, use `--exclude`.

**Default thresholds** are near the top of `mouse_line_tracker.py`:

```python
DRIFT_AMBER, DRIFT_RED = 5, 10      # JAX: refresh every 5-10 generations
F_AMBER, F_RED = 0.375, 0.5         # F after 2 / 3 generations of full-sib mating
```

You can also change them after the fact in the yellow cells on the **Line summary** sheet of the Excel file; status and colours update automatically.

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
| `No CSV file found` | Save the MCMS export into the same folder as `mouse_line_tracker.py`, or give its path: `python mouse_line_tracker.py "path\to\file.csv"`. |
| It picked the wrong CSV | It uses the newest file with `RepAllMice` in its name. Delete or move old exports, or name the file you want. |
| `Graphviz 'dot' not found - skipping pedigree trees` | Run `conda install -n mouse-tracker -c conda-forge graphviz`, then try again. |
| `KeyError` mentioning a column name | MCMS changed the export columns. The script needs: Animal Name, Birth Date, Arrival Date, Created Date, Sex, Life Status, Fate, Genotype, Father Name, Mother Name, Colony Prefix, Colony Name, Genetic Background, Current Mating, Cage. |
| Excel says the file is in use | Close the previous report in Excel before rerunning (outputs with the same date overwrite each other). |
