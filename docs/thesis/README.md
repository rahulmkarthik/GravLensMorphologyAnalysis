# Thesis

| Folder | Contents |
|---|---|
| `v1/` | The thesis as submitted in May 2025. `thesis_submitted.pdf` is the original file, unchanged. `thesis.tex` is a LaTeX source **reconstructed** from that PDF in December 2026, errors included |
| `v2/` | The corrected thesis (`thesis.tex`, `thesis.pdf`) and the list of what changed (`corrections.tex`, `corrections.pdf`) |
| `defense/` | Slides and speaking notes from 2025, unedited. They contain claims that version 2 withdraws |

Quote results from `v2/` only.

Both versions use the JCAP article style, `jcappub.sty` (SISSA Medialab, LaTeX Project Public License), included in each folder.

## Building

With [tectonic](https://tectonic-typesetting.github.io), inside `v1/` or `v2/`:

```bash
tectonic thesis.tex
```

The rebuilt `v1` has the same 30 pages and the same words as the original. Line breaks, some page breaks and font cuts differ, so
`thesis_submitted.pdf` remains the reference copy and the rebuilt PDF is not stored.

`python scripts/make_thesis_figures.py` writes the figures of `v2/` that no notebook makes and copies the rest from `figures/`. It
needs the data described in [../data.md](../data.md).
