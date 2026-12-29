# Provenance and notices

This package was extracted from Chain-Frost/ryan-tools at commit `28ea377ac759845e9d0ec039b5754648ad40224e`. The project's own contributions use the [Sustainable Use License 1.0](LICENSE). Third-party materials and dependencies retain their respective terms.

The project owner confirmed that Phantom-branch and Chain-Frost are accounts of the same author and that Charlie Finlay approved inclusion of his contributions. Preserve applicable contributor credit and source references.

## Engineering references

- *Australian Rainfall and Runoff* (1987), Vol. 1, Book IV, §1.4.7. Method references, coefficients, numerical table values and sample domains are represented in the implementation. The source excerpt's exact printing is unconfirmed. The Kimberley C ratios cite a secondary calculation sheet and carry a verification caveat for Book IV, p. 19.
- Flavell (2012), [doi:10.7158/W11-865.2012.16.1](https://doi.org/10.7158/W11-865.2012.16.1). Regional method implementations retain equation, table and section references, including the Pilbara factor nodes from Tables 3 and 4.

The project owner approved retaining the cited equations, transformed numerical tables and references. Source documents are excluded. Method applicability, validation and engineering acceptance requirements continue to apply.

## Rainfall attribution

The BoM Design Rainfall CSV reader and synthetic parser tests were transferred
from [Chain-Frost/pyrorb at 63c2496](https://github.com/Chain-Frost/pyrorb/tree/63c2496f844b3bd8170a5511b3073f74221448a4)
under the same [Sustainable Use License 1.0](LICENSE). The source files were
`src/pyrorb/bom_ifd.py` and `tests/test_bom_ifd.py`. The transfer excludes
model-specific Monte Carlo conversions and source rainfall datasets.

The Bathurst regression fixture in `tests/fixtures/rainfall-inputs/bathurst-worked-example.json` transcribes values from the Commonwealth of Australia, Bureau of Meteorology [ARR87 IFD worked example](https://www.bom.gov.au/water/designRainfalls/ifd-arr87/howtoIFDTool.shtml). The fixture records [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The fixture reformats the published values as JSON and adds an independently calculated rainfall depth.

Generated products using 2016 IFD material retain the ARR Data Hub reference and credit the Commonwealth of Australia, Bureau of Meteorology (2016), under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Hydrology Datapack source data and the AATOC workbook receipt and regression are outside this package.
