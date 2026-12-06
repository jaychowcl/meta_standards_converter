<!--
Authors

Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
https://github.com/jaychowcl
https://saezlab.org
https://www.ebi.ac.uk/about/teams/functional-genomics/
-->
# MSC curator reference

For installation and the usual conversion command, start with the [short curator guide](curators-guide.md). Use this reference when you need to check a warning, recover missing study information or choose different output.

- [Review a warning or confirm a publication or contact](#curation-warnings)
- [Recover an ArrayExpress IDF and SDRF](#recover-arrayexpress-files)
- [Understand protocol fields, column order and FASTQ links](#idf-and-sdrf-questions)
- [Find a command for a particular archive](#archive-examples)

## Reading conversion results

At the end of the run, MSC lists each study's result and the paths of any files it wrote. A **complete** study can still have fields that need a curator's judgment. A **partial** result means the study has missing information or conflicting evidence. Check the output paths and the reason given. For a **failed** conversion, start with the named stage and suggested action.

If an archive returns no public read records, check the accession and its release status. If the archive denies access, check access or supply the original files. During a long archive wait, MSC tells you when it will continue automatically.

A warning can identify an SDRF sample whose protocol could not be linked or a run whose read files are incomplete. Check the named sample or run against the original study before using those entries.

The command returns exit code 0 for a complete batch and 1 for a partial or failed conversion. A report or log can also fail after MSC has written the study files. Use the listed paths to find those files. When comparing runs, choose a fresh output folder and report filename. MSC protects existing files from accidental overwrite.

<a id="curation-warnings"></a>
## Finding metadata that needs curation

MSC shows grouped warnings by default. Each names the study, the number of affected records, up to three examples and an action. The short guide uses `-v` for more detail. Use `-vv` to see every affected location, or add `--report-json findings.json` to save them. Warnings beginning with `curation_` are advisory. They can appear in a complete conversion.

If you need to correct the study, save both the editable metadata and the findings. For example, run this command from the folder where you want to work.

```sh
msc-convert SRP224376 --out-type json --out packages -v --report-json findings.json
```

Open `findings.json` to find the warning and its suggested action. Make a copy of `packages/SRP224376.json` called `reviewed.json`. Edit that copy. For a curation warning, find the study name and `package_index` under `curation`. The first package in each study is 0. The `location` starting with `/` points to the field in that package. File and export warnings can give a filename, sample or run instead.

**Study publications.** MSC writes each paper explicitly linked to the study into the IDF. In SRP224376 the ENA study links to Europe PMC. The saved record at `/series/relation/2/publication` supplies PMID `37104526`, the DOI, the title and all six authors. A saved JSON export uses that evidence offline. Direct study values take precedence, and compatible records with matching identifiers fill gaps. Sample, experiment, run, analysis and assembly citations stay with their owners. A `curation_publication_conflict` warning points to incompatible identifiers. A `curation_publication_unrepresented` warning identifies a PMCID that still needs a PMID, DOI or bibliographic details for the IDF.

**Possible duplicate contact.** IDF `Person` columns describe study contacts. The paper's authors appear in `Publication Author List`. For `curation_probable_duplicate`, compare the names, institutions, identifiers and contact details. In SRP224376, two displayed contacts are named Rodolfo Aramayo. If you confirm they are the same person, keep the source records and add the other confirmed contributor IDs to one contributor's `extensions.msc_identity.same_as` list. For example, `"msc_identity": {"same_as": [{"ref": "contact-2"}]}` goes inside that contributor's `extensions` object. Use the actual IDs listed in your finding. MSC checks that the records agree before combining their IDF columns. Leave uncertain identities separate.

Export the reviewed copy to a new folder. These settings use the saved study without fetching more metadata.

```sh
msc-convert reviewed.json --in-type json --out-type magetab --magetab-view curator --enrichment off --no-expand-studies --out reviewed-magetabs
```

### What else gets checked?

**Invalid publication DOI.** MSC keeps the deposited text in the IDF. When PubMed supplies a valid DOI for that paper's PMID, the review message gives the original text, the PMID and the suggested correction. Check the paper before editing the saved study. Re-exporting that package offline keeps the suggestion. A package saved before this evidence was collected can still flag the original value for review.

| Area | What to look for |
| --- | --- |
| Study | Title, description, design, experimental type and identifiable contacts. |
| Publications | A study citation, a usable PMID, DOI or PMCID, and the paper's title, authors and status. |
| Samples | Source, organism, tissue or organ, developmental stage, disease, genotype, molecular material and applicable experimental factors. |
| Protocols | A type and description for the relevant steps, including extraction or library preparation where applicable. |
| Assays and runs | Assay-specific details such as library strategy, sequencing instrument or array design, plus run IDs and raw files. |
| Lookups | The provider, the identifier requested and whether the lookup failed, returned no match or returned incomplete information. |

The report distinguishes an empty field from a source value such as `unknown` or `not provided`. Values such as zero, `N/A` and `not applicable` are kept. Follow the evidence for the particular sample or assay before filling in a value. [How MSC assesses metadata](codebase.md#curation-assessment)

## Recover ArrayExpress files

An ArrayExpress accession normally uses the study's deposited IDF and SDRF. If BioStudies denies access or a required file is missing, MSC checks for an ENA study with an explicit link back to that accession. With a verified match, MSC can write valid **partial** files. The report and the IDF's `Comment[MSCSourceFallback]` identify the substitute source. Check the sample annotations and protocol descriptions against the originals. The terminal lists the files written, identifies the ENA study and gives a local import command. The JSON report and verbose log also record the archive accessions, reason and available HTTP status.

In the recorded conversions, BioStudies returned HTTP 403 for `E-MTAB-16245` and `E-MTAB-13162`. MSC used ENA studies `ERP185477` and `ERP149729`, respectively. Starting directly from `ERP185477` also looked for the linked ArrayExpress files. Its warning named `E-MTAB-16245` and reported the access denial. When a linked deposit is accessible, MSC identifies the deposited IDF and SDRF used for the matched study. An explicit 403 requires checking access or obtaining the deposited files. The warning for a temporary provider problem gives its own retry guidance.

On 2 December 2026 the public file service also returned HTTP 403 for both original files from each study. The study-info response said `Study not accessible` with both Requests and Chrome user-agent headers. The same check retrieved both deposited files for the public control study `E-MTAB-6486`. The administrative reason and release dates for the two inaccessible studies remain unknown.

If you have the original files, run this command in their folder. Replace `study.idf.txt` and `study.sdrf.txt` with their actual names.

```sh
msc-convert study.idf.txt --in-type magetab --sdrf-source study.sdrf.txt --out-type magetab --out recovered
```

A relative `--sdrf-source` can identify a file from your current folder or from the IDF's folder. If those paths identify two different files, MSC shows both paths. Give the absolute path of the intended SDRF. The `SDRF File` row inside an IDF always uses that IDF's folder.

When ENA initially returns zero search results, MSC checks the alias once more within the request budget. The summary shows how many results ENA returned and how many public records linked back to the requested study. An HTTP status belongs to the archive that returned it. Re-exporting saved fallback data identifies the earlier BioStudies response as recorded history.

Loading a verified ENA substitute can also happen with enrichment off. Re-exporting such a JSON package preserves its partial status and fallback history. [ArrayExpress loading and recovery](codebase.md#workflow-ae2json)

## IDF and SDRF questions

**Where is the submitted name?** A deposited `Comment[Submitted Name]` stays in its own IDF row, even when the investigation title differs. Other named study comments retain their supplied values too.

**Which protocols should I see?** Look in the IDF's `Protocol Type` and `Protocol Term Accession Number` rows. MSC supplies the sample collection protocol (`EFO_0005518`) and, for sequencing workflows, the nucleic acid sequencing protocol (`EFO_0004170`). The SDRF uses the corresponding protocol names in `Protocol REF`. A protocol type and accession identify the step. Its description can remain blank when the source gives no method. [Protocol handling](codebase.md#required-protocol-completion)

**Where is the experiment type?** Read `Comment[AEExperimentType]`. MSC preserves deposited values. For sequencing studies it checks each library's strategy and name, including the original descriptor in older saved JSON. A study with both bulk and single-cell libraries can list both types when the samples or runs identify their preparation. SRP224376 has libraries labelled `mRNAs` and `ncRNAs`, so its IDF lists both `RNA-seq of coding RNA` and `RNA-seq of non coding RNA`. Check the library record when MSC reports an ambiguous type. The separate legacy `Comment[AEExperiment]` field carries a value only when supplied.

**Where does `Description` appear?** Within each source, sample or extract block, MSC places `Description` before that block's first `Material Type` when both are present. If the study supplies just one of them, MSC keeps that field. For example, the recorded SRP224376 SDRF includes `Description` and omits `Material Type`.

**How are ontology terms chosen?** MSC completes a design or factor from a compatible declaration of the same term. It flags conflicting declarations for review. For a matched sample and channel, it can also fill a tissue accession or organism taxon from the linked record. In ERP000263 the selected `male` and `female` values retain their BioSamples PATO accessions on the corresponding `Sex` fields in both SDRF views.

<a id="magetab-curator-view"></a>
### Choosing the SDRF view

The short guide requests `--magetab-view curator`. The default `detailed` view includes the full run-file inventory. Both views keep the primary filenames and links. To compare views from the same saved JSON, choose a different output folder for each and use `--enrichment off --no-expand-studies`.

**Why are there fewer columns?** In the curator view, a generic `missing` in an optional characteristic becomes blank. The column is removed only if every row is blank and it has no meaningful unit, ontology term or other qualifier. Required characteristics and specific reasons such as `not collected` are retained. The curator view hides every occurrence of FASTQ `FORMAT`, `ROLE`, `BYTES` and `MD5`. It hides `URI`, `FORMAT`, `ROLE`, `BYTES` and `MD5` for `ARCHIVE_FILE` and `SUBMITTED_FILE`, and `ARCHIVE_FILE_NAME`. A submitted filename can be omitted when its exact basename is recoverable from a unique FASTQ URI on the same owner and run with compatible mate evidence. Unmatched names and repeated conflicting occurrences stay in the curator SDRF. The detailed view and saved JSON include the additional file details.

<a id="source-preserving-curator"></a>
#### Reviewing source-preserving exports

- **Files and measurements.** Curator retains deposited processed files, matrices and FTP annotations on their original workflow rows. Explicit native library names belong to their verified experiment and runs.
- **GEO series files.** Read the IDF's `Comment[Study supplementary file]` and `Comment[Study supplementary file type]` together. Each column position gives one series file and its supplied type, in GEO order. A file also supplied on a sample keeps that sample relationship in the SDRF.
- **ENA submitted names.** In the SDRF, read repeated `Comment[SUBMITTED_FILE_NAME]` columns on the scan identified by `Comment[ENA_RUN]`. The run's submitted names can repeat on each archive FASTQ row. Their order and filename suffixes do not assign them to mates. `Comment[FASTQ_URI]` gives the selected read file for that row.
- **Study design.** Authored protocol IDs keep their row positions. MSC identifies inferred steps in diagnostics. Experimental factors require an explicit design declaration or a submitted factor column. Unavailable normalization names and unassigned person contact details stay unset.
- **Headers and ownership.** Optional blank IDF headings are retained when submitted. Ontology declarations keep their deposited order and repetitions. The importer records legacy SDRF spellings and the document and cell of ambiguous annotations in `extensions.magetab`. A saved package from an earlier importer can lack this evidence.
- **Source diagnostics.** A curator rendering reports MSC channel markers, source conflicts, text normalization and fields supplied by ArrayExpress enrichment. Inspect `extensions.insdc.records` for the supplying archive, accession and canonical source field.
- **Study scope.** Repeat `--select-id` with the desired sample or run accessions, or set `input_options={"selected_ids": [...]}` in Python. MSC carries that membership through peer retrieval and replay of the saved JSON. A native records input uses its supplied members by default.
- **Short SDRF rows.** Strict parsing reports the invalid row. Set `--recover-trailing-blanks` for a structurally verified suffix of optional factor cells. Each accepted padding operation records its document, physical row, first missing column and count in `extensions.magetab.row_repairs`. Undeclared protocol references and ambiguous shifts require source clarification.

**Where are the array measurement files?** Look in the SDRF’s `Array Data File` column. For Agilent arrays, GEO often labels a deposited measurement file simply `TXT`. During `standard` or `curators` enrichment, MSC checks the first 32 KiB of each eligible GEO sample file for an Agilent Feature Extraction header with foreground intensities. The saved JSON keeps the verification with the original URL. A package saved before verification needs one online refresh. Subsequent exports can use `--enrichment off --no-expand-studies`. Files whose roles remain unclear appear under `Comment[Unclassified File]` in detailed output. The curator view omits those IDF rows and SDRF columns, including platform-qualified labels.

**Why does a GEO sample appear on two rows?** In GSE351836, `GSM10144894:channel2` identifies the epididymal tissue labelled Cy5. Channel 1 carries epicardial tissue labelled Cy3. Both rows share one GEO sample record and one measurement file. GSM10144895 reverses the tissue assignments. `Comment[msc_sample]` groups the rows under their sample accession and `Comment[msc_channel]` counts channels from zero for re-import. The organism part, developmental stage, disease and genotype template columns are blank here. The submitter recorded tissue, strain, sex and age in their own fields. [First GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10144894) · [Second GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM10144895)

**Which FASTQ links are primary?** Look in `Comment[FASTQ_URI]`. For example, the first mate of run SRR10231776 has the link `ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR102/076/SRR10231776/SRR10231776_1.fastq.gz`. The second mate has its own row. Both SDRF views of SRP224376 contained the same 144 primary ENA FTP entries across 96 runs.

MSC checks mates, lanes and index reads within each sample, experiment, run and workflow. When the preferred set is incomplete, MSC can select a verified complete alternative. If it cannot establish a single complete set, it warns and preserves the distinct inventories in the detailed view and saved JSON. Each primary file keeps its own link, size and checksum in the detailed export.

## Archive examples

MSC can recognise all five study accession types. The examples below specify the archive explicitly and write the default detailed MAGE-TAB to the `magetabs` folder. Substitute your own accessions. Add `--magetab-view curator` for the short guide's layout.

**GEO** (one or more studies)

```sh
msc-convert GSE12345 GSE54321 --in-type geo --out-type magetab --out magetabs
```

**ArrayExpress**

```sh
msc-convert E-MTAB-12345 --in-type ae_accession --out-type magetab --out magetabs
```

**SRA**

```sh
msc-convert SRP123456 --in-type sra --out-type magetab --out magetabs
```

**ENA**

```sh
msc-convert ERP123456 --in-type ena --out-type magetab --out magetabs
```

**DDBJ** (retrieved through ENA)

```sh
msc-convert DRP123456 --in-type ena --out-type magetab --out magetabs
```

## Main options

| Setting | When to use it |
| --- | --- |
| `--in-type` | Specify the input reader when you know the type. Omitting it enables automatic detection. |
| `--out-type` | Choose the output format. Use `magetab` for IDF/SDRF files and `json` for an editable study package. Other outputs include `tsv`, `csv`, `h5ad` and `obs`. |
| `--out` | Set an output folder. The CLI uses the current directory by default. The aliases are `--outdir` and `-o`. |
| `--magetab-view` | Choose `curator` or `detailed` when exporting MAGE-TAB. This setting controls presentation. |
| `--enrichment` | Choose which additional metadata MSC retrieves and how it handles conflicting annotations. |

<a id="enrichment-presets"></a>
### Choosing enrichment

| Mode | What it does |
| --- | --- |
| `standard` (default) | Checks applicable linked repositories. Keeps populated GEO values when GEO is the primary input. Otherwise, preference for conflicting source annotations is explicit ArrayExpress, then GEO, then SRA/ENA. Alternatives remain available for review. |
| `curators` | Keeps populated values from the primary source and carries out native and publication preparation. Use it when you want to limit comparisons with other study repositories. |
| `off` | Uses the supplied metadata and disables supplementary enrichment. |

Verified related-study expansion is enabled independently. Add `--no-expand-studies` to keep only the requested study. When comparing ENA and SRA, the primary provider keeps its populated values and the peer can fill gaps. Scientific disagreements can produce valid partial output. Look for `Comment[MSCConflict]` in MAGE-TAB to see the competing values and why one was selected. GEO exports retain source annotations, and derived files remain available in JSON. [Source fidelity](codebase.md#geo-source-fidelity) · [Conflict and assay evidence](codebase.md#fidelity-contracts)

## Forcing a platform

MSC normally detects the platform. If the deposited evidence supports a particular platform and you need its layout, list the available choices.

```sh
msc-convert --list-platform-handlers
```

- `plate_single_cell_sequencing`
- `droplet_single_cell_sequencing`
- `tenx_v2_droplet_single_cell_sequencing`
- `tenx_v3_droplet_single_cell_sequencing`
- `single_cell_sequencing`
- `spatial_sequencing`
- `bulk_sequencing`
- `sequencing`
- `array`
- `generic`

Choose the most specific handler supported by the study. For example, the following command uses the 10x v3 layout and still detects the input archive automatically.

```sh
msc-convert GSE12345 --out-type magetab --platform-handler tenx_v3_droplet_single_cell_sequencing --out magetabs
```

## Additional options

**Troubleshooting.** For a missing file, check the path and its companion files. For a permission or disk-space error, check the output folder. For support, share the study accession and the **Technical details for support** section at the end of the terminal output. It gives the archive response or the point where MSC stopped. A quiet run can keep a detailed log with this command.

```sh
msc-convert GSE100 --out-type json --out results --quiet --log-file run.jsonl --log-format jsonl
```

The log captures DEBUG by default even when the terminal is quiet. Use `--progress plain` for text progress, `--progress off` to hide it, or `--report-json -` to send a structured report to standard output. Human summaries use standard error. [CLI options](codebase.md#unified-cli) · [Logging and progress](codebase.md#conversion-logging)

**Saved studies.** Keep a saved JSON file together with its matching `.msc-receipt` to retain its review history. A separately edited copy has an unknown earlier review status. If a file and its receipt disagree, restore the matching pair or convert the original study again.

**Retrieval limits.** The CLI accepts `--metadata-timeout-seconds` and `--metadata-max-requests`. Both are unlimited by default. Each input shares its allowance across metadata requests, including retries and redirects. When a limit is reached, MSC can return valid partial metadata if available.

**Python.** Pass enrichment through `PreparationPolicy`, retrieval limits through `RuntimeOptions` and MAGE-TAB display settings through `output_options`. This example uses the primary source's populated values and requests the compact SDRF. [Python interface](codebase.md#unified-converter)

```python
from meta_standards_converter.converters import Converter, PreparationPolicy, RuntimeOptions

result = Converter().convert(
    "SRP224376",
    outdir="magetabs",
    out_type="magetab",
    preparation=PreparationPolicy(enrichment="curators"),
    output_options={"magetab_view": "curator"},
    runtime=RuntimeOptions(metadata_timeout_seconds=900, metadata_max_requests=1000),
)
```
