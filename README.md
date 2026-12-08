# snpdex

snpdex reads the raw data file from a consumer DNA test (23andMe, AncestryDNA,
MyHeritage or FamilyTreeDNA) and shows which of your variants appear in
[ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/), NCBI's archive of clinically
relevant variants, and what [ClinPGx](https://www.clinpgx.org/) (formerly
PharmGKB) says about your genotypes and drug response. It also lists
trait associations from the [GWAS Catalog](https://www.ebi.ac.uk/gwas/). It runs on your own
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
- Downloads the catalogues you select, and checks ClinVar's MD5 checksum. The
  web interface lists every catalogue with its size and licence, and you can
  untick any of them; see [Catalogues](#catalogues).
- **Health findings (ClinVar):** variants you carry that ClinVar classifies as
  pathogenic, likely pathogenic, conflicting with a pathogenic submission, risk
  factor, drug response or protective. Each shows the number of copies, the
  conditions, ClinVar's review stars and the population frequency. Rare
  variants are flagged. Benign and uncertain classifications are left out.
- **Medicine findings (ClinPGx):** the statement ClinPGx makes for your exact
  genotype, for example "Patients with the AG genotype may have…", with the
  drugs and the level of evidence from 1A to 4.
- **Trait associations (GWAS Catalog):** variants in your file whose risk
  allele you carry, from genome-wide association studies. snpdex keeps
  associations with p < 5×10⁻⁸ that name one rsID and one risk allele. Studies
  that report the same variant, allele and trait are merged into the strongest,
  with the number of studies. Each shows the trait, the number of copies, the
  p-value, the effect size and the study. These findings rank below ClinVar and
  ClinPGx, ordered by p-value. A statistical link in a population is not a diagnosis, and one
  variant usually shifts the odds only a little.
- **Genotype ratings (SNPedia, optional):** SNPedia's community-written rating of
  your exact genotype, with its magnitude, good or bad, and a one-line summary.
  These rank below every other source. See [SNPedia ratings and strand](#snpedia-ratings-and-strand).
- Checks the chip against ClinVar: when too many of your calls have a base that
  ClinVar does not list at that position, it warns that the file may use
  another strand or build.
- Search, filters, sorting and paging; export to CSV, Excel or JSON; printing.
- Optional plain-language explanations and a chat about your results with a
  local [Ollama](https://ollama.com) model.

Chip files, ClinVar and ClinPGx all report alleles on the plus strand, so
snpdex compares their alleles directly. GWAS Catalog risk alleles need one more
step; see [GWAS risk alleles and strand](#gwas-risk-alleles-and-strand).

## Catalogues
A catalogue is one downloadable data set. These are available:
| Catalogue | Adds | Download | Default |
|---|---|---|---|
| ClinVar | Health findings | 200 MB | yes |
| ClinPGx | Medicine findings | 2 MB | yes |
| GWAS Catalog | Trait associations | 75 MB | yes |
| GWAS trait categories | A category filter on the Traits tab, such as "Cancer" or "Lipid or lipoprotein measurement". It covers about 90% of associations; traits the file does not list have no category. | 20 MB | yes |
| MedGen inheritance | Inheritance of each ClinVar condition. With it, one copy of a pathogenic variant of a recessive condition reads "most likely a carrier", and a dominant one "may be affected". When a variant's conditions list both modes, or the mode is X-linked, snpdex gives no verdict. | 18 MB | yes |
| ClinGen gene-disease validity | ClinGen's verdict (definitive, disputed, ...) on the gene and condition behind a ClinVar finding. It also supplies the inheritance when MedGen has none. | 2 MB | no |
| SNPedia genotype ratings | Trait and health ratings of your genotype from SNPedia: magnitude, good or bad, a summary. Community-written, not a clinical classification. Licensed CC BY-NC-SA 3.0, so not for commercial use. | 27 MB | no |
Tick the catalogues in **Data** in the web interface. The choice is stored in
the database and decides what the next update downloads, including
`snpdex update`. Selecting an add-on selects the catalogue it needs, unless
that is already downloaded. Unticking a catalogue stops updating it; the data
already downloaded stays until you replace it. The two add-ons that read
ClinVar's condition IDs need a ClinVar download made with this version.

To add a catalogue, add an entry to `catalog.All` in `internal/catalog`, an
importer to `internal/update` and the tables it fills to `internal/store`. The
web interface, `--only` and the `--<id>-url` and `--<id>-file` flags pick it up
from the registry.

## GWAS risk alleles and strand

The GWAS Catalog gives each risk allele as the study reported it. Most studies
use the plus strand, which chip files use too: in a random sample of 274
checked against dbSNP, 273 were on the plus strand. A study that used the
minus strand reports the complementary base, for example T for A.

The catalog has no list of each variant's alleles to check against. dbSNP has
one, but it is a 1.6 GB download. snpdex therefore keeps the allele as
reported in its database and decides the strand from your own call when it
matches your genotype. With R the reported risk allele and C its complement
(A and T, C and G), and assuming the site has two alleles:

| Your call | What it means | What snpdex does |
|---|---|---|
| Contains R | Consistent with the plus strand. | Uses R as reported. |
| Contains neither R nor C | You carry no risk allele on either strand. | No finding. |
| Heterozygous and contains C, for example R = T and the call A/G | The site's two alleles are A and G, so T cannot be one of them: the study reported the minus strand. | Uses C, counts 1 copy and marks the finding "strand converted". |
| Homozygous C/C, for example R = T and the call A/A | Either the site is A/T and you have no copies, or the study reported the minus strand and you have two. | Leaves the association out and counts it. |

A converted finding shows both alleles: the risk allele on the plus strand and
the allele the study reported. `snpdex stats` and the Traits tab report how
many associations were converted and how many were left out.

The rule was checked against ClinVar, which lists the plus-strand alleles of
about 10,000 GWAS lead SNPs. Over every possible call at those sites, it gave
29,450 correct results as reported, 254 correct conversions and no wrong
results, and left out 1,623 calls as unclear.

One case cannot be detected. At an A/T or C/G site both strands use the same
two bases, so a minus-strand report looks like a plus-strand one, and a
homozygous result there can be wrong. About 6% of GWAS lead SNPs are such
sites. Heterozygous calls at these sites are always right, because one copy
of either base is one copy of the risk allele.

## SNPedia ratings and strand
SNPedia has no official data dump. snpdex downloads a third-party scrape of it
(`genomics-commons/snpedia` on Hugging Face), pinned to one commit and checked
against a SHA-256 checksum, so the file cannot change without a new snpdex
release. `--snpedia-url` overrides the address, and then the checksum is not
checked. `--snpedia-file` imports a local copy, gzipped or not.
The scrape holds about 105,000 genotype pages. snpdex keeps the single-base
genotypes with a magnitude above 0 whose page does not mention ClinVar or
ClinGen, about 8,000 of them. Most of the others were written by a bot from
ClinVar, which snpdex reads itself.
SNPedia writes each genotype on the strand its `Orientation` field names. For
variants on the minus strand the alleles must be complemented to match a chip
file. snpdex decides this per variant:
1. If ClinVar is downloaded and lists the variant, its alleles decide when
   they fit SNPedia's alleles only as written or only complemented. This
   overrides SNPedia's field. For the variants snpdex keeps that ClinVar also
   lists on the minus strand, the field disagreed with ClinVar in about 6%.
2. Otherwise SNPedia's `Orientation` decides. This covers variants ClinVar
   does not list and A/T and C/G variants, where both strands use the same two
   bases. There a wrong label cannot be detected, and the rating may belong to
   the opposite genotype.
3. With no orientation, the alleles are taken as written.
Each finding says which of these decided, and marks "strand converted" when it
complemented the alleles.
## Quick start

```sh
make build
./bin/snpdex import ~/Downloads/genome_John_Doe.zip   # the .zip as downloaded, or the .txt/.csv inside it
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
| `snpdex update` | Downloads the selected catalogues. `--only clinvar,gwas` downloads the ones you name instead; `--<id>-file`, for example `--clinvar-file`, imports a local copy for offline use, and `--<id>-url` changes the download location. |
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

### Portainer

Portainer cannot run one-off commands such as `docker compose run --rm import`,
and the distroless image has no shell for its container console. Deploy only
the server and use the web interface: drop your raw data file on the setup
page, then click **Download** to fetch the reference data.

1. Go to **Stacks → Add stack**, choose **Web editor** and paste:

   ```yaml
   services:
     snpdex:
       image: docker.io/frostyslav/snpdex:latest
       ports:
         - "8080:8080"
       environment:
         # The host names or IP addresses you open snpdex with, without the
         # port. Other Host headers are rejected to block DNS rebinding.
         SNPDEX_ALLOWED_HOSTS: "192.168.1.50,nas.local"
         OLLAMA_URL: http://host.docker.internal:11434
       extra_hosts:
         - "host.docker.internal:host-gateway"
       volumes:
         - snpdex_data:/data
       restart: unless-stopped
       read_only: true
       cap_drop: [ALL]
       security_opt:
         - no-new-privileges:true

   volumes:
     snpdex_data:
   ```

2. Deploy the stack and open `http://<host>:8080`.

This differs from `docker-compose.yml` in three ways:

- The port is published on all interfaces, because Portainer often manages
  another machine, such as a NAS, that you reach over the network.
- `SNPDEX_ALLOWED_HOSTS` must list the address you type in the browser.
  Without it, snpdex answers "unexpected Host header" with status 403.
- There is no `./input` bind mount. A relative path in a web-editor stack
  points into Portainer's own data directory. Use an absolute host path if you
  want to mount a folder.

snpdex has no login. With the port open, anyone who can reach it can read your
genome, so keep it on a network you trust or put it behind a reverse proxy
with authentication.

To build the image on the host instead of pulling it, choose **Repository** as
the build method, point it at this repository and set the compose path to
`docker-compose.build.yml`, with the same port and `SNPDEX_ALLOWED_HOSTS`
changes.

## Privacy and security

- The server listens on localhost by default and has no login. If you bind it
  to another address, anyone who can reach that address can read your genome,
  and snpdex logs a warning.
- Requests whose `Host` header is not localhost are rejected, which blocks DNS
  rebinding attacks from web pages. Use `--allowed-host` to allow other names.
- Cross-site requests that change state are rejected. A strict Content
  Security Policy is set, and the interface loads nothing from CDNs.
- snpdex contacts only NCBI, ClinPGx, ClinGen and EMBL-EBI, to download public files, Hugging Face
  if you select the SNPedia catalogue, and your Ollama server if you use the AI features. Nothing about your genome is sent
  to them. The interface says what is sent to Ollama.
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
- The **GWAS Catalog** is maintained by NHGRI-EBI under the
  [EMBL-EBI terms of use](https://www.ebi.ac.uk/about/terms-of-use/). Please
  cite it if you publish results
  ([how](https://www.ebi.ac.uk/gwas/docs/about)). snpdex downloads the
  ontology-annotated associations file from the
  [GWAS Catalog FTP site](https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/);
  the download is about 75 MB and holds 1.2 million rows. Importing it needs
  little memory, because rows go straight into the database.

- **MedGen** is public NCBI data. Its inheritance relations come from OMIM
  records that NCBI redistributes; snpdex reads only the inheritance mode of
  each condition.
- **ClinGen** data is released under
  [CC0](https://clinicalgenome.org/docs/terms-of-use/); attribution is
  requested.
- **SNPedia** content is licensed
  [CC BY-NC-SA 3.0](https://creativecommons.org/licenses/by-nc-sa/3.0/): give
  credit to SNPedia, do not use it commercially, and share what you build from
  it under the same licence. That includes exports that contain SNPedia text.
  SNPedia is owned by MyHeritage and has its own
  [terms of use](https://www.snpedia.com/index.php/SNPedia:Terms_of_Use).
  snpdex downloads a third-party scrape, not SNPedia itself, so check that the
  scrape is current and accurate for your purpose.
- The GWAS trait category file comes from the same
  [FTP site](https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/) and
  under the same terms as the catalog.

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
SNPDEX_CLINVAR_VCF=clinvar.vcf.gz SNPDEX_CLINPGX_ZIP=clinicalAnnotations.zip \
SNPDEX_GWAS_ZIP=gwas-catalog-associations_ontology-annotated-full.zip \
SNPDEX_SNPEDIA_DB=snpedia.sqlite go test ./...
```

| Package | Responsibility |
|---|---|
| `internal/genome` | Parsing and normalizing raw data files |
| `internal/clinvar` | Reading the ClinVar VCF and classifying records |
| `internal/clinpgx` | Reading ClinPGx clinical annotations |
| `internal/gwas` | Reading GWAS Catalog associations |
| `internal/efo` | Reading the GWAS trait categories |
| `internal/medgen` | Reading MedGen inheritance modes |
| `internal/clingen` | Reading ClinGen gene-disease validity |
| `internal/snpedia` | Reading SNPedia genotype ratings |
| `internal/catalog` | The list of catalogues, their sizes, licences and defaults |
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
