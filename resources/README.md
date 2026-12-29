# resources/

`manifest.yaml` lists every external file Cleo reads (file name in `resources.cache_dir`, md5 or content fingerprint,
version). The rule `resources_download` fetches a missing file into `resources.cache_dir` (default `resources/cache/`,
git-ignored) from `<resources.base_url>/<file>`, or from the Zenodo record named under `zenodo:` in the manifest when
`resources.base_url` is null, and keeps it only when its md5 equals the manifest's (CLEO-E801; a failed download or no
md5 to check: CLEO-E807). You can also copy the files in yourself under the names in the manifest.
The rules check each file's content (see `docs/INSTALL.md`, "Resource files", which also lists which files are fetched).
The monocyte and islet general priors are in the record; the skin general prior (GeneHancer layer) is not
redistributed: supply your copy, or your own prior (`prior.source: user`).
