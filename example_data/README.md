# Built-in examples

This folder holds the built-in example runs. They are **not in the code
repository**: when you choose an example and it is not here yet, the app
downloads it from <https://www.gudalab-rtools.net/TetonFlow/example/>
with a progress bar ("the example data is downloading, please wait"),
unpacks it here and loads it. Once it is here it loads at once.

| Folder | Run | What it holds |
|---|---|---|
| `hela_lpp/` (default) | Element ACE-3376 | HeLa, untreated vs lambda phosphatase: RNA, protein, phospho-protein, Cell Painting, morphology, images |
| `a549_crispr/` | Element WHTF-1078 | A549 IL-1β time course × CRISPR screen: protein, phospho-protein, Cell Painting, morphology, guides, images (no RNA) |

The download address and each zip's SHA-256 are in
`config/example_download.json`. Each example's own `SOURCE.md` gives its
provenance and the citation.

**Without internet access**, install an example by hand: download
`TetonDAVis_example_<id>.zip` from the address in the config file and
unzip it here, so that `example_data/<id>/RawCellStats.parquet` exists. Or
build it from Element's public bucket:

    python setup/make_example_data.py example_data/hela_lpp --example hela_lpp
