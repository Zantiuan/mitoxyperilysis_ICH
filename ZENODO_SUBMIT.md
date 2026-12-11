# GitHub vs Zenodo — what to upload and how

Short answer: **upload the code repository to BOTH**. GitHub makes the code browsable and versioned; Zenodo gives it a citable DOI, which is what journals and reviewers can reference. Zenodo can be linked to GitHub so each release is archived automatically.

---

## 1. What in this manuscript needs a public deposit?

Two places in the manuscript explicitly promise public code:

- **Section 2.7 (Data and code availability):** "Analysis scripts are available at [REPOSITORY URL — to be provided]."
- **Data availability statement:** "Analysis scripts are available at [REPOSITORY URL]."

Both must be replaced with a real URL/DOI before submission. The data themselves are already public in GEO (GSE167593, GSE149317, GSE228222, GSE266602, GSE288102, GSE290311) and do **not** need to be re-deposited. Only the analysis code, gene sets, and figure-export scripts require a repository. This folder (`repo_for_github/`) is exactly that deposit — 6.3 MB, no large data.

## 2. Recommended workflow (GitHub + Zenodo)

1. **Create a GitHub repository** (public), e.g. `ich-mitoxyperilysis`. Keep it simple; do not initialize with extra files that would conflict.
2. **Push this folder's contents** to the repo root:
   ```
   git init
   git add .
   git commit -m "Initial release: ICH mitoxyperilysis analysis code and figures"
   git branch -M main
   git remote add origin https://github.com/<USER>/<REPO>.git
   git push -u origin main
   ```
3. **Archive on Zenodo:**
   - Go to https://zenodo.org → log in (GitHub login works).
   - "New upload" → *GitHub* → select the repository → Zenodo will archive the current release.
   - Fill metadata: title, authors, description, license (MIT), keywords. Zenodo reads `CITATION.cff` automatically if present.
   - Publish → Zenodo issues a DOI like `10.5281/zenodo.XXXXXXX`.
   - Add the Zenodo badge/DOI to the GitHub README (Zenodo gives you the markdown snippet).
4. (Optional but recommended) Enable automatic archiving on each GitHub **release/tag** via the Zenodo GitHub app, so future versions get their own DOIs.

## 3. Then update the manuscript

Replace the two placeholders in `docs/manuscript_IBRO_draft.md` with the GitHub URL **and/or** the Zenodo DOI. Suggested wording:

- Section 2.7: "Analysis scripts are available at https://github.com/<USER>/<REPO> (archived at https://doi.org/10.5281/zenodo.XXXXXXX)."
- Data availability statement: same URL/DOI.

Finally, fill `CITATION.cff` (authors, real repository URL, Zenodo DOI) and remove the placeholder strings.

## 4. What NOT to upload

- `data/` (711 MB of raw/processed expression matrices) — regenerate from GEO; excluded by `.gitignore`.
- Any `*.rds`, `*.gz`, `*.tar` objects.
- OpenGWAS tokens or `.Renviron` — excluded by `.gitignore`. Keep credentials private.

## 5. Author information still required in the manuscript

Independent of the repository, the manuscript still needs a title page with corresponding-author email/address, CRediT contributions, and acknowledgements/funding. These are author-supplied and cannot be inferred from the analysis.
