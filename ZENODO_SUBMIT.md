# GitHub vs Zenodo — what to upload and how

Short answer: **upload the code repository to BOTH**. GitHub makes the code browsable and versioned; Zenodo gives it a citable DOI, which is what journals and reviewers can reference. Zenodo can be linked to GitHub so each release is archived automatically.

**Current status:** the repository is created and populated at
**https://github.com/Zantiuan/mitoxyperilysis_ICH** (branch `main`), and has been archived on Zenodo with DOI
**10.5281/zenodo.25108075** (https://doi.org/10.5281/zenodo.25108075). The Zenodo record still has placeholder creator metadata — update it with the real author names.

---

## 1. What in this manuscript needs a public deposit?

Two places in the manuscript promise public code, and both have been filled with the real GitHub URL:

- **Section 2.7 (Data and code availability)** — points to the GitHub URL; Zenodo DOI placeholder retained.
- **Data availability statement** — same.

The data themselves are already public in GEO (GSE167593, GSE149317, GSE228222, GSE266602, GSE288102, GSE290311) and do **not** need to be re-deposited. Only the analysis code, gene sets, and figure-export scripts require a repository. This folder is exactly that deposit — 6.3 MB, no large data.

---

## 2. Zenodo archiving — remaining steps

1. Go to **https://zenodo.org** and log in (a GitHub login works).
2. **New upload → GitHub** → authorize Zenodo's GitHub app if prompted → select repository **`Zantiuan/mitoxyperilysis_ICH`** → Zenodo archives the current `main` release.
3. Fill metadata: title, authors, description, license (MIT), keywords. Zenodo reads `CITATION.cff` automatically if present.
4. **Publish** → Zenodo issues a DOI like `10.5281/zenodo.XXXXXXX`.
5. Add the Zenodo DOI badge to the GitHub README (Zenodo supplies the markdown snippet) and commit that change.
6. (Recommended) Enable automatic archiving on each GitHub **release/tag** through the Zenodo GitHub app, so future versions get their own DOIs.

The initial `git init / commit / push` step is already done. For reference, the command that was used:

```
git init -b main
git add -A
git commit -m "Initial release: mitoxyperilysis ICH analysis code, gene sets and figures"
git remote add origin https://github.com/Zantiuan/mitoxyperilysis_ICH.git
git push -u origin main
```

---

## 3. Then update the manuscript and metadata

The DOI has been issued and inserted into `docs/manuscript_IBRO_draft.md` (Section 2.7 and Data availability statement) and into the `doi` field of `CITATION.cff`. Final wording now reads:

- Section 2.7: "...available at https://github.com/Zantiuan/mitoxyperilysis_ICH, archived at https://doi.org/10.5281/zenodo.25108075."
- Data availability statement: same URL/DOI.

No DOI is invented here — insert only the real value issued by Zenodo.

---

## 4. What NOT to upload

- `data/` (711 MB of raw/processed expression matrices) — regenerate from GEO; excluded by `.gitignore`.
- Any `*.rds`, `*.gz`, `*.tar` objects.
- OpenGWAS tokens or `.Renviron` — excluded by `.gitignore`. Keep credentials private.

---

## 5. Author information still required in the manuscript

Independent of the repository, the manuscript still needs a title page with corresponding-author email/address, CRediT contributions, and acknowledgements/funding. These are author-supplied and cannot be inferred from the analysis. The `CITATION.cff` author fields likewise need the real author names before the Zenodo archive is published.
