# snpdex

snpdex reads the raw data file from a consumer DNA test (23andMe, AncestryDNA,
MyHeritage or FamilyTreeDNA) and shows which of your variants appear in
[ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/), NCBI's archive of clinically
relevant variants, and what [ClinPGx](https://www.clinpgx.org/) (formerly
PharmGKB) says about your genotypes and drug response. It runs on your own
machine as a single binary with an embedded web interface. Your genome is never
uploaded.

> snpdex is for education and research. It is not a medical device. Consumer
> chips test about 600,000 preselected positions and often miscall rare
> variants: in a UK Biobank study, most very rare pathogenic variants called by
> chips were not confirmed by sequencing
> ([Weedon et al., BMJ 2021](https://doi.org/10.1136/bmj.n214)). Confirm
> anything that matters with a clinical test.

## What it does

- Imports raw data from 23andMe, AncestryDNA, MyHeritage and FamilyTreeDNA.
  The format, delimiter and column layout are detected from the content, and
  `.zip` and `.gz` downloads work as they are.
- Downloads the GRCh37 release of ClinVar and the ClinPGx clinical annotations
  in one step, about 200 MB, and checks ClinVar's MD5 checksum.
- **Health findings (ClinVar):** variants you carry that ClinVar classifies as
  pathogenic, likely pathogenic, conflicting with a pathogenic submission, risk
  factor, drug response or protective. Each shows the number of copies, the
  conditions, ClinVar's review stars and the population frequency. Rare
  variants are flagged. Benign and uncertain classifications are left out.
- **Medicine findings (ClinPGx):** the statement ClinPGx makes for your exact
  genotype, for example "Patients with the AG genotype may have…", with the
  drugs and the level of evidence from 1A to 4.
- Checks the chip against ClinVar: when too many of your calls have a base that
  ClinVar does not list at that position, it warns that the file may use
  another strand or build.
- Search, filters, sorting and paging; export to CSV, Excel or JSON; printing.
- Optional plain-language explanations and a chat about your results with a
  local [Ollama](https://ollama.com) model.

Chip files, ClinVar and ClinPGx all report alleles on the plus strand, so
snpdex compares alleles directly and never guesses a strand flip.

## Quick start

```sh
make build
./bin/snpdex import ~/Downloads/genome_John_Doe.zip
./bin/snpdex update
./bin/snpdex serve
```

Then open <http://127.0.0.1:8080>. You can also import the file and download
the reference data from the web interface.

## Commands

| Command | What it does |
|---|---|
| `snpdex serve` | Web interface. Listens on `127.0.0.1:8080` by default. |
| `snpdex import FILE` | Imports a raw data file and reports no-calls, indels, duplicates and unreadable rows. |
| `snpdex update` | Downloads ClinVar and ClinPGx. `--only clinvar` or `--only clinpgx` updates one; `--clinvar-file` and `--clinpgx-file` import local copies for offline use. |
| `snpdex stats` | Prints a summary and your most important findings. |
| `snpdex convert FILE` | Writes the file as a sorted TSV: rsid, chromosome, position, genotype. |
| `snpdex healthcheck` | Checks a running server. Used by the Docker health check. |

Run `snpdex <command> -h` for flags.

### Data

Everything is stored in one SQLite file, `snpdex.db`, in the data directory:
`--data-dir` or `$SNPDEX_DATA_DIR`. The default is
`~/Library/Application Support/snpdex` on macOS and `~/.local/share/snpdex` on
Linux. The file and directory are readable by their owner only, because the
file holds your genome.

An update replaces a source in one transaction, so a failed or cancelled update
leaves the previous data in place. `snpdex update` can run while the server is
running; the server picks up the new data without a restart.

## Raw data conversion

Import follows the checks from OwnGenome's
[chip data guide](https://geiserx.github.io/OwnGenome/chip-data-guide/):

- 23andMe: tab-separated, combined genotype column (`AG`).
- AncestryDNA: two allele columns; chromosomes 23 and 25 are X, 24 is Y and 26
  is MT; `0` is a no-call.
- MyHeritage and FamilyTreeDNA: quoted CSV, often with CRLF line endings.
- The genome build is read from the header. A header naming build 36 or 38
  gives a warning, because ClinVar positions are GRCh37; matching uses rsIDs.
- A file in which more than 5% of rows can't be read is rejected as probably
  cut off.

`snpdex convert` writes the sorted TSV that `bcftools convert --tsv2vcf` reads,
so you can follow the rest of OwnGenome's guide to build a GRCh38 VCF. Use
`--drop-mt` for 23andMe files, which number mitochondrial positions on hg19's
chrM rather than the rCRS.

## Docker

```sh
# Prebuilt image (docker.io/frostyslav/snpdex)
docker compose up -d
docker compose run --rm import /input/genome.zip   # the file goes in ./input
docker compose run --rm update

# Build locally
docker compose -f docker-compose.build.yml up -d --build
docker compose -f docker-compose.build.yml run --rm import /input/genome.zip
docker compose -f docker-compose.build.yml run --rm update
```

The image is built on `gcr.io/distroless/static-debian13:nonroot`. The compose
files publish the port on `127.0.0.1` only and run the server read-only with all
capabilities dropped. Each compose file lists the environment variables you can
set in its header.

## Privacy and security

- The server listens on localhost by default and has no login. If you bind it
  to another address, anyone who can reach that address can read your genome,
  and snpdex logs a warning.
- Requests whose `Host` header is not localhost are rejected, which blocks DNS
  rebinding attacks from web pages. Use `--allowed-host` to allow other names.
- Cross-site requests that change state are rejected. A strict Content
  Security Policy is set, and the interface loads nothing from CDNs.
- snpdex contacts only NCBI and ClinPGx, to download public files, and your
  Ollama server if you use the AI features. Nothing about your genome is sent
  to NCBI or ClinPGx. The interface says what is sent to Ollama.
- Request logs record paths, never query strings, because searches can name
  genes.

## Data sources and licences

snpdex contains no third-party data; it downloads it to your machine.

- **ClinVar** is provided by NCBI without restrictions on use. Please cite
  ClinVar if you publish results ([how](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/)).
- **ClinPGx** data is licensed
  [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/) and
  [may not be sold](https://www.clinpgx.org/page/dataUsagePolicy). If you
  share exports that contain ClinPGx statements, keep the attribution and
  licence.

## Development

```sh
make test        # tests with the race detector
make hooks       # install git hooks (needs prek and a git repo)
make lint        # run all checks (golangci-lint, actionlint, hygiene)
make docker      # build the image
```

Tests against the real releases are skipped unless you point them at
downloaded files:

```sh
SNPDEX_CLINVAR_VCF=clinvar.vcf.gz SNPDEX_CLINPGX_ZIP=clinicalAnnotations.zip go test ./...
```

| Package | Responsibility |
|---|---|
| `internal/genome` | Parsing and normalizing raw data files |
| `internal/clinvar` | Reading the ClinVar VCF and classifying records |
| `internal/clinpgx` | Reading ClinPGx clinical annotations |
| `internal/store` | SQLite database and cached findings |
| `internal/update` | Downloading and importing the reference data |
| `internal/analysis` | Matching, filters, sorting, statistics |
| `internal/export` | CSV, XLSX and JSON export |
| `internal/ollama` | Ollama client and prompts |
| `internal/server` | HTTP API, middleware, embedded web interface |

The only third-party Go module is the pure-Go SQLite driver
[modernc.org/sqlite](https://gitlab.com/cznic/sqlite), so the binary stays
static.

## Acknowledgements

snpdex was inspired by [OSGenome](https://github.com/mentatpsi/OSGenome) and
[OSGenome2](https://github.com/mentatpsi/OSGenome2) by Shay Maor and
contributors.

## License

[MIT](LICENSE). The downloaded data keeps its own terms; see [NOTICE](NOTICE).
