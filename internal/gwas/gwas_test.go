package gwas

import (
	"archive/zip"
	"bytes"
	"errors"
	"math"
	"strings"
	"testing"
	"time"
)

var header = strings.Join([]string{
	"DATE ADDED TO CATALOG", "PUBMEDID", "FIRST AUTHOR", "DATE", "JOURNAL", "LINK", "STUDY", "DISEASE/TRAIT",
	"INITIAL SAMPLE SIZE", "REPLICATION SAMPLE SIZE", "REGION", "CHR_ID", "CHR_POS", "REPORTED GENE(S)", "MAPPED_GENE",
	"UPSTREAM_GENE_ID", "DOWNSTREAM_GENE_ID", "SNP_GENE_IDS", "UPSTREAM_GENE_DISTANCE", "DOWNSTREAM_GENE_DISTANCE",
	"STRONGEST SNP-RISK ALLELE", "SNPS", "MERGED", "SNP_ID_CURRENT", "CONTEXT", "INTERGENIC", "RISK ALLELE FREQUENCY",
	"P-VALUE", "PVALUE_MLOG", "P-VALUE (TEXT)", "OR or BETA", "95% CI (TEXT)", "PLATFORM [SNPS PASSING QC]", "CNV",
	"MAPPED_TRAIT", "MAPPED_TRAIT_URI", "STUDY ACCESSION", "GENOTYPING TECHNOLOGY",
}, "\t") + "\n"

type row struct {
	pubmed, author, date, journal, study, trait string
	gene, risk, snps, freq, p, mlog, effect, ci string
	mapped, accession                           string
}

func (r row) line() string {
	f := make([]string, 38)
	f[1], f[2], f[3], f[4], f[6], f[7] = r.pubmed, r.author, r.date, r.journal, r.study, r.trait
	f[14], f[20], f[21], f[26], f[27], f[28] = r.gene, r.risk, r.snps, r.freq, r.p, r.mlog
	f[30], f[31], f[34], f[36] = r.effect, r.ci, r.mapped, r.accession
	return strings.Join(f, "\t") + "\n"
}

func base() row {
	return row{pubmed: "1", author: "Doe J", date: "2017-10-23", journal: "Nature", study: "A study", trait: "Breast cancer",
		gene: "MAPK10", risk: "rs100-C", snps: "rs100", freq: "0.29", p: "4E-12", mlog: "11.4", effect: "1.2", ci: "[1.1-1.3]",
		mapped: "breast carcinoma", accession: "GCST1"}
}

func parse(t *testing.T, rows ...row) (*Release, []Association) {
	t.Helper()
	var b strings.Builder
	b.WriteString(header)
	for _, r := range rows {
		b.WriteString(r.line())
	}
	var got []Association
	rel, err := Parse(strings.NewReader(b.String()), func(a *Association) error {
		got = append(got, *a)
		return nil
	})
	if err != nil {
		t.Fatal(err)
	}
	return rel, got
}

func TestParseKeepsSignificantSingleVariantRows(t *testing.T) {
	weak := base()
	weak.risk, weak.snps, weak.p = "rs101-A", "rs101", "1E-6"
	unknownAllele := base()
	unknownAllele.risk, unknownAllele.snps = "rs102-?", "rs102"
	indel := base()
	indel.risk, indel.snps = "rs103-CT", "rs103"
	haplotype := base()
	haplotype.risk, haplotype.snps = "rs104-A; rs105-G", "rs104; rs105"
	noRSID := base()
	noRSID.risk, noRSID.snps = "chr1:123-A", "chr1:123"
	mismatch := base()
	mismatch.risk, mismatch.snps = "rs106-A", "rs107"
	lower := base()
	lower.risk, lower.snps, lower.freq = "rs108-g", "rs108", "NR"
	// p-values this small do not fit in a float64; the strongest associations
	// in the catalog look like this.
	tiny := base()
	tiny.risk, tiny.snps, tiny.p, tiny.mlog = "rs109-T", "rs109", "2E-1000", ""
	threshold := base()
	threshold.risk, threshold.snps, threshold.p, threshold.mlog = "rs110-T", "rs110", "5E-8", ""

	rel, got := parse(t, base(), weak, unknownAllele, indel, haplotype, noRSID, mismatch, lower, tiny, threshold)
	if rel.Rows != 10 || rel.Skipped != 7 || rel.Kept != 3 || len(got) != 3 {
		t.Fatalf("rows=%d skipped=%d kept=%+v", rel.Rows, rel.Skipped, got)
	}
	a := got[0]
	// -log10(4E-12), from the p-value text rather than the rounded PVALUE_MLOG column.
	want := Association{RSID: "rs100", Gene: "MAPK10", Trait: "breast carcinoma", Allele: "C", PValue: "4E-12", MLogP: 12 - math.Log10(4),
		Effect: "1.2 [1.1-1.3]", RiskAF: 0.29, HasRiskAF: true, PubMed: "1", Author: "Doe J", Journal: "Nature",
		Date: "2017-10-23", Study: "A study", Accession: "GCST1"}
	if a != want {
		t.Errorf("association = %+v\nwant          %+v", a, want)
	}
	if b := got[1]; b.RSID != "rs108" || b.Allele != "G" || b.HasRiskAF {
		t.Errorf("second = %+v", b)
	}
	if c := got[2]; c.RSID != "rs109" || c.PValue != "2E-1000" || c.MLogP < 999.69 || c.MLogP > 999.7 {
		t.Errorf("tiny p-value = %+v", c)
	}
}

func TestMLogP(t *testing.T) {
	cases := []struct {
		text, mlog string
		want       float64
		ok         bool
	}{
		{"4E-12", "99", 11.39794, true}, // the text wins over the derived column
		{"4E-12", "", 11.39794, true},
		{"NR", "11.5", 11.5, true}, // the column is the fallback
		{"1E-500", "", 500, true},
		{"0.001", "", 3, true},
		{"1e-8", "NR", 8, true},
		{"0", "", 0, false},
		{"", "", 0, false},
		{"2", "", 0, false}, // not a p-value
		{"abc", "", 0, false},
	}
	for _, c := range cases {
		got, ok := mlogP(c.text, c.mlog)
		if ok != c.ok || (ok && (got < c.want-1e-4 || got > c.want+1e-4)) {
			t.Errorf("mlogP(%q, %q) = %v, %v; want %v, %v", c.text, c.mlog, got, ok, c.want, c.ok)
		}
	}
}

func TestParseFallsBackToReportedTraitAndGene(t *testing.T) {
	r := base()
	r.mapped, r.gene = "", "NR"
	r.trait = "Reported trait"
	_, got := parse(t, r)
	if a := got[0]; a.Trait != "Reported trait" || a.Gene != "" {
		t.Errorf("association = %+v", a)
	}
}

func TestParseRejectsOtherFiles(t *testing.T) {
	for name, in := range map[string]string{
		"empty":          "",
		"wrong columns":  "a\tb\n1\t2\n",
		"nothing usable": header + func() string { r := base(); r.p = "0.5"; return r.line() }(),
	} {
		if _, err := Parse(strings.NewReader(in), func(*Association) error { return nil }); err == nil {
			t.Errorf("%s: want an error", name)
		}
	}
}

func TestParseStopsWhenCallbackFails(t *testing.T) {
	stop := errors.New("stop")
	calls := 0
	_, err := Parse(strings.NewReader(header+base().line()+base().line()), func(*Association) error { calls++; return stop })
	if !errors.Is(err, stop) || calls != 1 {
		t.Errorf("err=%v calls=%d", err, calls)
	}
}

func TestReadZip(t *testing.T) {
	var b bytes.Buffer
	zw := zip.NewWriter(&b)
	w, err := zw.CreateHeader(&zip.FileHeader{Name: "gwas-catalog-download-associations-alt-full.tsv", Modified: time.Date(2026, 11, 18, 12, 0, 0, 0, time.UTC)})
	if err != nil {
		t.Fatal(err)
	}
	_, _ = w.Write([]byte(header + base().line()))
	if err := zw.Close(); err != nil {
		t.Fatal(err)
	}
	rel, err := ReadZip(bytes.NewReader(b.Bytes()), int64(b.Len()), func(*Association) error { return nil })
	if err != nil {
		t.Fatal(err)
	}
	if rel.Created != "2026-11-18" || rel.Kept != 1 {
		t.Errorf("release = %+v", rel)
	}
	if _, err := ReadZip(strings.NewReader("not a zip"), 9, func(*Association) error { return nil }); err == nil {
		t.Error("want an error for a file that is not a zip")
	}
}
