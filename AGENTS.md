# AGENTS.md — DOSE

## Git history: never rewrite, never force-push

DOSE's `.git` is ~380 MB because large data files were committed historically and
later deleted. **The rewrite needed to shrink it is deliberately off-limits** —
this was verified against both remotes:

- `origin` (GitHub `YuLab-SMU/DOSE`): `devel` is a **protected branch**
  (`GH006: Cannot force-push to this branch`).
- `upstream` (`git.bioconductor.org:packages/DOSE`): Bioconductor's receive-hooks
  **reject any non-fast-forward / rewritten history by design** (`DENIED by
  fallthru` / `hook declined`).

The release workflow in the `Makefile` depends on the two remotes sharing one
history: `make update` merges `upstream/devel` *and* `origin/devel`, `make push`
pushes to both. A rewritten history that only landed on GitHub would leave the
remotes as unrelated histories and break that workflow.

**Do not run `git filter-repo`, `bfg`, or `git lfs migrate` on this repo, and do
not force-push `devel` — even to "fix" or shrink it.** Keep the history as-is.

## Fresh clones are ~380 MB — clone shallow/partial when you can

Full-history clones are unavoidable when you need history, but for throwaway
or CI clones use:

```bash
git clone --depth 1 git@github.com:YuLab-SMU/DOSE.git          # fastest
git clone --filter=blob:none git@github.com:YuLab-SMU/DOSE.git # partial
```

## Large data files: keep them out of the repo

- The package's data (HPO/HDO/MPO sqlite, NCG.gson) does **not** live in the
  repository. It is generated weekly by `.github/workflows/update-data.yml` and
  published to the `gh-pages` branch, which `R/` downloads at runtime via
  `yulab.utils` (`https://yulab-smu.top/DOSE`).
- Do not commit new large files to `devel`. If a file genuinely must be
  versioned inside the repo, use `git-lfs` **forward-only** — commit the
  `.gitattributes` first, then the files; never `git lfs migrate` (rewrites
  history, see above). Check first that the file is not needed by
  `R CMD build/check`: Bioconductor builders handle LFS content poorly.

## Weekly data refresh: an upstream outage warns, it does not fail the run

`.github/workflows/update-data.yml` (Sunday 00:00 UTC; `workflow_dispatch` also
allowed) regenerates HPO/HDO/MPO/NCG and deploys them to `gh-pages`. Each source
step is `continue-on-error`; the last step decides the outcome:

- source failed **and** its previously published file is still on `gh-pages` →
  `::warning::` plus a job-summary line, exit 0. The site keeps the previous
  file, and an upstream outage is not something this repository can fix.
- source failed and there is **no** published file to fall back on → `::error::`
  and exit 1, because that would drop the dataset from the site.

So a green run does not by itself mean every dataset moved: read the warning
annotation or the run summary. Live example: since 2026-10-27
`www.network-cancer-genes.org` serves only a "Site down for maintenance"
placeholder (homepage `Last-Modified: 2026-10-27`) and `download.php` returns
404. `Rscript data-raw/create-NCG.R` reproduces it and stops in ~2s with that
message; HPO/HDO/MPO are unaffected. There is no second official endpoint for
NCG — do not invent a replacement URL or vendor a stale copy into the repo.

## Remotes

- `origin` = GitHub `YuLab-SMU/DOSE`
- `upstream` = Bioconductor `packages/DOSE`
- Publish with `make push` (pushes both), refresh locally with `make update`.

## Human–mouse ORA mapping contract

- The mouse-source `interpretDisease()` path uses a separate strict mapper; do
  not relax the shared organism/ontology guard or the existing model mapper.
- Determine class cardinalities and reciprocal partner degrees from the complete
  supplied homology report before selecting query, background, or HDO genes.
  Human Entrez IDs can recur across classes; class-local 1:1 is insufficient.
- Project query and explicit mouse background with the same map, then intersect
  both with the actual scoring HDO annotation. Preserve the full mapping audit
  outside target-linked evidence so empty results remain inspectable.
- Validate scalar ORA controls before any mapping-related early return; vector
  cutoffs can be recycled into invalid result rows by downstream filtering.
- Verification: export `R_LIBS_USER=~/Rlib`, follow `make rd` / `make check`;
  focused offline regression: `tests/testthat/test-interpretDisease-mouse-ora.R`.
  The standalone `data-raw/audit-mouse-human-ortholog.R` audits a local complete
  report without runtime dependencies. Do not vendor large source reports.
