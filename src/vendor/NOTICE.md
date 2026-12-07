# Bundled third-party files

`generate_report.py` inlines these into every `report.html`, so the report is a single
self-contained file that works offline / on networks that block public CDNs. They are
unmodified release files (MIT licensed); the licence/copyright banner inside each file is kept.

| File | Project | Version | Licence | Source |
|---|---|---|---|---|
| `jquery-3.7.1.min.js` | [jQuery](https://jquery.com) | 3.7.1 | MIT | npm `jquery@3.7.1` (`dist/jquery.min.js`) |
| `jquery.dataTables-1.13.8.min.js` | [DataTables](https://datatables.net) | 1.13.8 | MIT | npm `datatables.net@1.13.8` (`js/jquery.dataTables.min.js`) |
| `jquery.dataTables-1.13.8.min.css` | DataTables default styling | 1.13.8 | MIT | npm `datatables.net-dt@1.13.8` (`css/jquery.dataTables.min.css`) |

Notes:

- The DataTables 1.13.8 JS file carries a `DataTables 1.13.7` banner upstream; the file is identical to the
  one at tag `1.13.8` of `DataTables/Dist-DataTables`.
- The 1.13.x stylesheet draws its sort arrows with CSS, so it has no image or font dependencies.

To upgrade, replace the files (keep the version in the filename), then update the `VENDOR_FILES`
mapping at the top of `generate_report.py` and this table.
