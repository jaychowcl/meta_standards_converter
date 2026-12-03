<!--
Authors

Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
https://github.com/jaychowcl
https://saezlab.org
https://www.ebi.ac.uk/about/teams/functional-genomics/
-->
# MSC production workflows and settings

Use the production image to convert study metadata into a MAGE-TAB IDF/SDRF pair, MSC JSON package with a receipt, or a CSV/TSV sample table. The same converter serves command-line and HTTP requests. OBS from a metadata package requires expression assembly and belongs to the separate full MSC distribution. Sequencing studies can still describe deposited read files in ordinary metadata exports.

<a id="run"></a>
## Load, run and identify the image

Load the supplied Linux amd64 archive with `docker load -i <archive.tar>` after running `sha256sum -c <archive.tar.sha256>` in its directory. Set `MSC_IMAGE` to the loaded tag. A receiving team can also build the named target from a clean checkout.

~~~sh
revision=$(git rev-parse HEAD)
MSC_IMAGE="msc-production:9.0.0-$(git rev-parse --short=12 HEAD)"
docker build --platform linux/amd64 --target production --build-arg VCS_REF="$revision" -t "$MSC_IMAGE" .
docker run --rm "$MSC_IMAGE" msc-convert --help
docker run --rm -p 127.0.0.1:8080:8080 -v msc-job-data:/data "$MSC_IMAGE"
~~~

To export an image and SHA-256 sidecar from the committed source, run `scripts/build-production-image.sh`. It writes to `docker/` by default and accepts another destination directory as its first argument.

The default command serves HTTP on port 8080 and runs one conversion worker. Check `/ready`, `/v1/capabilities` and `/openapi.json`. Capabilities include the version and Git revision. The service uses UID/GID 10001, a private writable `/data` volume for jobs and SQLite, and temporary storage under `/tmp`. An operator using a bind mount must grant that UID write access. A named volume uses the image's directory ownership. Keep one service per volume. Public ingress, TLS and the frontend belong to the deploying team.

<a id="examples"></a>
## Five workflows

**1. Public accession to MAGE-TAB.** Choose a study accession and the desired SDRF view. The default reader recognises GEO, ArrayExpress/BioStudies and INSDC identifiers. SR/PRJNA/SAMN families normally use SRA, ER/PRJEB/SAMEA use ENA, and other supported prefixes use the INSDC preference. Provider availability and access rights affect results.

~~~sh
mkdir -p results
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/results:/out" "$MSC_IMAGE" \
  msc-convert SRP224376 --out-type magetab --magetab-view curator --out /out --report-json /out/findings.json
curl -sS http://127.0.0.1:8080/v1/jobs -H 'Content-Type: application/json' \
  -d '{"out_type":"magetab","inputs":[{"id":"study","sources":["SRP224376"]}],"output_options":{"magetab_view":"curator"}}'
~~~

**2. Supply a deposited IDF and SDRF.** Put the files under a local `inputs` directory and preserve the original filenames. Repeat the SDRF part for a study with several SDRFs. An explicit SDRF override belongs to an IDF file or URL. In the browser request, a file reference must identify an uploaded file or an approved HTTPS provider.

~~~sh
docker run --rm --network none --user "$(id -u):$(id -g)" \
  -v "$PWD/inputs:/in:ro" -v "$PWD/results:/out" "$MSC_IMAGE" \
  msc-convert /in/study.idf.txt --sdrf-source /in/study.sdrf.txt --out-type json \
  --enrichment off --no-expand-studies --out /out
curl -sS http://127.0.0.1:8080/v1/jobs \
  -F 'request={"out_type":"json","preparation":{"enrichment":"off","expand_studies":false},"inputs":[{"id":"deposit","in_type":"magetab","sources":["study.idf.txt"],"companions":{"sdrf":["study.sdrf.txt"]}}]}' \
  -F 'files=@inputs/study.idf.txt' -F 'files=@inputs/study.sdrf.txt'
~~~

**3. Reuse saved MSC JSON.** Upload `study.json` and `study.json.msc-receipt` together and reference only `study.json` in `sources`. MSC validates the receipt against the package bytes and dataset identities. A mismatched pair fails. A bare package can be converted with unknown prior history. For an offline export from supplied metadata set enrichment to `off` and expansion to false.

**4. Generate a sample table.** Choose `tsv` or `csv` for sample-level metadata. Columns include sample and series accession, organism and available annotations. The delimiter is the output choice. A file with ordinary tabular sample values is an export, while a MAGE-TAB SDRF is a specific supported input with an associated IDF.

~~~sh
docker run --rm --network none --user "$(id -u):$(id -g)" \
  -v "$PWD/inputs:/in:ro" -v "$PWD/results:/out" "$MSC_IMAGE" \
  msc-convert /in/study.json --out-type tsv --enrichment off --no-expand-studies --out /out
~~~

**5. Run an ordered batch.** Save the following as `batch.json` alongside the supplied files. Manifest version 2.0 requires unique IDs and a nonempty **array** of sources for every input. CLI manifest paths resolve from the manifest directory. HTTP manifest paths resolve within its upload directory. Per-input output options override the job defaults. Per-input preparation replaces the complete policy.

~~~json
{"schema_version":"2.0","inputs":[
  {"id":"saved","sources":["study.json"],"preparation":{"enrichment":"off","expand_studies":false}},
  {"id":"archive","sources":["ERP185477"],"preparation":{"enrichment":"curators","expand_studies":false}}
]}
~~~

~~~sh
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/inputs:/in:ro" -v "$PWD/results:/out" "$MSC_IMAGE" \
  msc-convert --input-manifest /in/batch.json --out-type csv --out /out --report-json /out/batch-report.json
curl -sS http://127.0.0.1:8080/v1/jobs \
  -F 'request={"out_type":"csv","input_manifest":"batch.json"}' \
  -F 'files=@inputs/batch.json' -F 'files=@inputs/study.json' -F 'files=@inputs/study.json.msc-receipt'
~~~

For each accepted HTTP request save the returned job ID and token. Use the same token on status and downloads. A browser should fetch the file bytes with the authorization header.

~~~sh
curl -sS -H "Authorization: Bearer $MSC_JOB_TOKEN" "$MSC_URL/v1/jobs/$MSC_JOB"
curl -fsS -H "Authorization: Bearer $MSC_JOB_TOKEN" "$MSC_URL/v1/jobs/$MSC_JOB/download" -o results.zip
~~~

<a id="option-crosswalk"></a>
## Metadata CLI option crosswalk

Boolean CLI settings below support their explicit `--no-` forms wherever indicated by ±. The API accepts booleans. Null or omitted per-reader/output controls keep MSC defaults. Run the production image's help to see the exact accepted spellings.

| CLI option | Public API control or operator behavior |
| --- | --- |
| Positional `INPUT...`, `--in-type`, `--out-type` | `inputs[].sources`, `in_type`, `out_type`. One output type for all inputs. CLI accepts local paths, accessions, supported URLs and directories. HTTP accepts job-local uploads, approved URLs and accessions. |
| `-h`, `--help`, `--list-input-types`, `--list-output-types`, `--list-platform-handlers` | Discovery. UI obtains the choices from `/v1/capabilities`. |
| `--input-manifest` | Uploaded `input_manifest` or individually described `inputs`. An uploaded directory is referenced by relative name. |
| `--out`, `--outdir`, `-o`, `--outfile` | CLI destination. An exact file suits one single-file result. MAGE-TAB pairs and batches need a directory. HTTP generates a fresh directory and returns artifact IDs. |
| `--enrichment`, ±`--expand-studies`, ±`--linked-metadata`, ±`--peer-provider` | `preparation` object at job or input level. Defaults are standard enrichment, expansion on, linked/peer on when applicable. |
| ±`--remove-empty`, repeatable `--sdrf-source`, `--evidence-dir` | GEO reader `remove_empty`; explicit MAGE-TAB companions; native-accession `include_evidence` toggle. The service selects the evidence directory. |
| `--insdc-default` | `insdc_default`, normally `ena`; may be `sra`. |
| `--magetab-view`, `--platform-handler` | MAGE-TAB only. Detailed or curator view; automatic or one registered handler. |
| ±`--aggregate`, ±`--allow-invalid` | Group JSON/CSV/TSV per logical input; optionally emit a CSV/TSV with projector-reported errors. Both default off. |
| `--replacement-profile`, `--replacement-profile-file` | Inline `output_options.replacement_profile` or uploaded `replacement_profile_file` for MAGE-TAB or sample tables. |
| ±`--recursive`, ±`--fail-fast` | `recursive`, `fail_fast`. Both default off. By default other inputs continue after an unsuccessful one. |
| ±`--overwrite`, repeatable `--reserved-path` | CLI file protection. Each HTTP job receives a private workspace and never replaces an earlier job's outputs. |
| `--resource-profile`, repeatable `--resource-override FIELD=VALUE` | CLI operator settings. Profiles are `standard` or `large`. The public service uses the standard profile and bounded cache/download allowances. |
| `--metadata-timeout-seconds`, `--metadata-max-requests` | CLI per-input retrieval budgets. Service operators configure the ceilings listed below. Each input shares its budget across applicable metadata requests. |
| Repeatable `--allowed-host`, alias `--asset-host` | Trusted CLI operator can extend retrieval hosts. The public service enforces provider HTTPS roots, validates redirects through MSC retrieval policy, and returns the supported suffixes in capabilities. |
| `--report-json PATH` or `-` | Machine-readable results. `-` writes JSON to stdout, with human output on stderr. HTTP provides the report endpoint. |
| `-v`, `--verbose`, `-vv`, `-q`, `--quiet`, `--log-file`, `--log-format`, `--log-file-level`, `--progress` | CLI logging controls. Formats are text/JSONL and progress modes are auto/plain/off. The UI uses progress fields and report findings. The operator owns service logs. |

<a id="operation"></a>
## Operation, limits and verification

The service accepts each request into a fresh directory before queuing it. A single worker starts a separate converter process for each job, and SQLite records its state. Persist the volume across restarts. Queued jobs remain eligible, interrupted running jobs are identified, and completed files are served by job and artifact ID. Access requires the job's bearer token. Expired jobs become unavailable and are removed during worker housekeeping.

| Environment variable | Default and meaning |
| --- | --- |
| `MSC_DATA_DIR`, `MSC_PORT` | `/data` and `8080` |
| `MSC_MAX_BODY_BYTES` | 134217728 bytes per HTTP submission including multipart framing. JSON job descriptions and uploaded configuration documents have a 1 MiB limit. |
| `MSC_MAX_FILES`, `MSC_MAX_INPUTS`, `MSC_MAX_JOBS` | 128 uploaded files, 32 logical inputs, 64 retained jobs including queued/running jobs. |
| `MSC_METADATA_TIMEOUT_SECONDS`, `MSC_METADATA_MAX_REQUESTS` | 300 seconds and 200 metadata requests per input. |
| `MSC_JOB_TIMEOUT_SECONDS`, `MSC_RETENTION_SECONDS` | 1800 seconds maximum execution and 86400 seconds of results retention after the job ends. |

A worker finishing describes execution of the request. Inspect the report for each study's execution, completeness, validation and publication fields. CLI exit 0 means a complete batch, 1 can accompany valid partial files or an operational failure, and 2 indicates a usage/configuration error. For an archive fallback, distinguish the inaccessible deposit from the source actually used.

To verify a built image using only recorded inputs, mount the repository's test studies and acceptance script read-only. The script invokes the installed CLI, starts the installed HTTP server on loopback, and compares artifact bytes. It also checks IDF/SDRF reimport, receipt replay, both table delimiters, batch overrides, missing companions, and rejection of expression manifests. It stops a service with active and queued jobs, restarts it on the same volume, and checks job ownership and expiry on downloads. To replay a recorded partial conversion, mount its saved MSC JSON and adjacent receipt read-only and append `--partial /path/to/study.json`.

~~~sh
docker run --rm --network none -v "$PWD/tests/fixtures/studies:/fixtures:ro" \
  -v "$PWD/scripts/verify_production_image.py:/verify.py:ro" "$MSC_IMAGE" python /verify.py /fixtures
~~~

[Frontend integration and result examples](production-ui-spec.md) · [Curator reference](curators-reference.md) · [Converter contracts](codebase.md#unified-converter)
