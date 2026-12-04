<!--
Authors

Created by jaychowcl @ Saez-Rodriguez Group & EMBL-EBI Functional Genomics Team on May 2026
https://github.com/jaychowcl
https://saezlab.org
https://www.ebi.ac.uk/about/teams/functional-genomics/
-->
<a id="guide-to-meta_standards_converter"></a>

# MSC curator guide

Use [Meta Standards Converter (MSC)](https://github.com/jaychowcl/meta_standards_converter) to create MAGE-TAB files from a GEO, ArrayExpress, SRA, ENA or DDBJ study.

Created by [jaychowcl](https://github.com/jaychowcl) at the [Saez-Rodriguez Group](https://saezlab.org) and [EMBL-EBI Functional Genomics Team](https://www.ebi.ac.uk/about/teams/functional-genomics/), May 2026.

<a id="installation"></a>

## Install once

For a first installation, open a terminal with Conda and run these three lines in order.

```sh
conda create -n msconverter -c conda-forge python=3.12 pip git
conda activate msconverter
pip install "git+https://github.com/jaychowcl/meta_standards_converter.git"
```

<a id="update-an-existing-installation"></a>

## Update an existing installation

If you already have MSC installed, run these two lines to get the latest fixes. Then continue to **Convert a study**.

```sh
conda activate msconverter
python -m pip install --force-reinstall "git+https://github.com/jaychowcl/meta_standards_converter.git@main"
```

<a id="converting-to-mage-tab"></a>
<a id="choosing-the-sdrf-view"></a>
<a id="magetab-curator-view"></a>

## Convert a study

In a new terminal, run `conda activate msconverter` first. Copy the command below and replace only `SRP224376` with your study accession. MSC recognises the archive automatically.

```sh
msc-convert SRP224376 --out-type magetab --magetab-view curator --out magetabs -v
```

<a id="forcing-a-platform"></a>

### Force a platform handler

Add `--platform-handler NAME` to your command, using a name from the [curator reference](curators-reference.md#forcing-a-platform).

<a id="reading-conversion-results"></a>

## Open the results

Open the `magetabs` folder where you ran the command. You can open both text files in a spreadsheet.

- **IDF** (`.idf.txt`) describes the study, its contacts and protocols.
- **SDRF** (`.sdrf.txt`) lists the samples and their primary file links.

The terminal lists the files it saved and anything you need to check.

- **complete** — The files are ready to review. Check any curator warnings.
- **partial** — Open the listed files. If MSC recovered an ArrayExpress study from ENA, check its sample annotations and protocol descriptions. The message shows how to import the originals.
- **failed** — Read the error for the next step. If you need help, share the technical details at the end.

<a id="main-options"></a>
<a id="enrichment-presets"></a>
<a id="finding-metadata-that-needs-curation"></a>
<a id="curation-warnings"></a>
<a id="additional-options"></a>

For help with warnings and missing information, see the [curator reference](curators-reference.md).
