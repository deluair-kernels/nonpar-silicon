# Empirical inputs

Verified 2026-12-31. Counts exclude headers. SHA-256 covers the exact bytes of each named file.

| File | Rows | Columns | SHA-256 |
|---|---:|---:|---|
| [sipp1991_401k.csv](sipp1991_401k.csv) | 9,915 | 14 | `d4d4a8a4a06f7ebf89b9b9b96139ef0c2ca31178be728770d6c747f8dc8f51c4` |
| [gsw.csv.gz](gsw.csv.gz) | 114,394 | 4 | `1d4beacc744a0984288505ed570b96855fe45a1c6c8334476b5cf785f2a6dbce` |
| gsw.csv after decompression | 114,394 | 4 | `4bf22fea3800f1e5f4b7b78eefc323c64fb33ae37e321bd23a5bea4d3dd5019a` |

## 1991 Survey of Income and Program Participation

Byte copy of `/tmp/sota-data/sipp1991_401k.csv`. This is the [401(k) analysis sample documented in hdm](https://rdrr.io/cran/hdm/man/pension.html). At least one household member works and none is self-employed. Income (`inc`) and net financial assets (`net_tfa`) are in US dollars. Eligibility (`e401`) and participation (`p401`) are separate binary indicators.

An R comparison selected the CSV's 14 columns by name from the [CRAN mirror of pension.rda](https://github.com/cran/hdm/blob/master/data/pension.rda) (SHA-256 `5c279644a2cc19af43ad6e15d6f70eb7ec4868103855dc6dfbba5766a6e49970`). The two files have different record order. Sorting both lexicographically on all selected columns gave zero unequal cells, retaining duplicates. The committed file preserves the staged order.

## US nominal Treasury curve, 1961-06-14 through 2026-12-18

Source is the [Federal Reserve Board staff Gürkaynak, Sack and Wright data](https://www.federalreserve.gov/data/nominal-yield-curve.htm). The staged snapshot `/tmp/sota-data/feds200628.csv.gz` has SHA-256 `7bef895bfc687ab9ac9c801cc6548c934a184d08b7abc4a662ec8e9199eaa0e5`, 17,093 dated rows and 100 columns after nine metadata lines. The staff series is revisable.

For each source date in order and each maturity from 1 through 7 years, retain pairs with neither field equal to `NA`. Write `date` as YYYYMMDD, `years` as an integer, `zero` from SVENY01–07 and `forward` from SVENF01–07 without changing the original decimal text. Both rates are continuously compounded in percent. The resulting 16,342 dates each supply seven distinct maturity observations. The CSV uses LF endings and gzip with mtime zero. All engines read the same decompressed bytes.
