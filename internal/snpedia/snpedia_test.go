package snpedia

import (
	"database/sql"
	"errors"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

const (
	mthfrSNP = "{{Rsnum\n|rsid=1801133\n|Gene=MTHFR\n|Chromosome=1\n|Orientation=minus\n|StabilizedOrientation=minus\n|geno1=(C;C)\n}}\nProse about [[rs1801133]].\n"
	plusSNP  = "{{Rsnum\n|rsid=334\n|Gene_s=HBB\n|Orientation=plus\n}}\n"
	mthfrCT  = "{{Genotype\n|rsid=1801133\n|allele1=C\n|allele2=T\n|magnitude=2.2\n|repute=Bad\n" +
		"|summary=1 copy of [[C677T|the C677T]] allele of '''MTHFR''' = 65% efficiency{{PMID|1}}\n}}\nIt is found in approximately\n* 48%\n"
	mthfrTT = "{{Genotype\n| allele1 = T\n| allele2 = T\n| rsid = 1801133\n|magnitude=2.8\n|repute=Bad\n|summary=homozygous\n}}"
	stub    = "{{Genotype\n|rsid=796065311\n|allele1=A\n|allele2=A\n|magnitude=0\n|repute=Good\n|summary=common in clinvar\n}}"
	fromCV  = "{{Genotype\n|rsid=886039983\n|allele1=A\n|allele2=G\n|magnitude=6\n|repute=Bad\n|summary=BRCA1 variant\n}}\nConsidered pathogenic in ClinVar."
	actions = "{{Genotype\n|rsid=5\n|allele1=A\n|allele2=G\n|magnitude=3\n|repute=Bad\n|summary=x\n}}\n{{Include|ClinGen Actionability BRCA1}}"
)

func writeCache(t *testing.T, pages map[string][2]string) string { // title -> {category, content}
	t.Helper()
	path := filepath.Join(t.TempDir(), "cache.sqlite")
	db, err := sql.Open("sqlite", path)
	if err != nil {
		t.Fatal(err)
	}
	defer func() { _ = db.Close() }()
	if _, err := db.Exec(`CREATE TABLE pages (title TEXT PRIMARY KEY, category TEXT, content TEXT, scraped_at TEXT)`); err != nil {
		t.Fatal(err)
	}
	for title, p := range pages {
		if _, err := db.Exec(`INSERT INTO pages VALUES (?, ?, ?, '2026-05-20T22:11:57.990478+00:00')`, title, p[0], p[1]); err != nil {
			t.Fatal(err)
		}
	}
	return path
}

func TestReadDB(t *testing.T) {
	path := writeCache(t, map[string][2]string{
		"Rs1801133":        {"snp", mthfrSNP},
		"Rs334":            {"snp", plusSNP},
		"Rs1801133(C;T)":   {"genotype", mthfrCT},
		"Rs1801133(T;T)":   {"genotype", mthfrTT},
		"Rs796065311(A;A)": {"genotype", stub},
		"Rs886039983(A;G)": {"genotype", fromCV},
		"Rs5(A;G)":         {"genotype", actions},
		"Rs334(-;A)":       {"genotype", strings.ReplaceAll(mthfrCT, "1801133", "334")}, // an indel
		"Rs334(T;A)":       {"genotype", strings.ReplaceAll(mthfrCT, "1801133", "334")},
	})
	got := map[string]Genotype{}
	rel, err := ReadDB(path, func(g *Genotype) error {
		got[g.RSID+":"+g.A1+g.A2] = *g
		return nil
	})
	if err != nil {
		t.Fatal(err)
	}
	if rel.Version != "2026-05-20" {
		t.Errorf("version = %q", rel.Version)
	}
	if len(got) != 3 {
		t.Fatalf("kept %d genotypes, want 3: %+v", len(got), got)
	}
	ct := got["rs1801133:CT"]
	want := Genotype{RSID: "rs1801133", A1: "C", A2: "T", Magnitude: 2.2, Repute: "Bad",
		Summary: "1 copy of the C677T allele of MTHFR = 65% efficiency", Gene: "MTHFR", Orientation: OrientationMinus}
	if ct != want {
		t.Errorf("C;T = %+v\nwant %+v", ct, want)
	}
	if tt := got["rs1801133:TT"]; tt.Magnitude != 2.8 || tt.Summary != "homozygous" {
		t.Errorf("T;T (spaced parameters) = %+v", tt)
	}
	// The alleles are sorted whichever way the title writes them.
	if ta := got["rs334:AT"]; ta.Gene != "HBB" || ta.Orientation != OrientationPlus {
		t.Errorf("T;A = %+v", ta)
	}
}

func TestReadDBStopsOnError(t *testing.T) {
	path := writeCache(t, map[string][2]string{"Rs1801133(C;T)": {"genotype", mthfrCT}})
	boom := errors.New("boom")
	if _, err := ReadDB(path, func(*Genotype) error { return boom }); !errors.Is(err, boom) {
		t.Errorf("err = %v", err)
	}
}

func TestReadDBRejectsOtherFiles(t *testing.T) {
	path := filepath.Join(t.TempDir(), "other.sqlite")
	db, err := sql.Open("sqlite", path)
	if err != nil {
		t.Fatal(err)
	}
	if _, err := db.Exec("CREATE TABLE t (x)"); err != nil {
		t.Fatal(err)
	}
	_ = db.Close()
	if _, err := ReadDB(path, func(*Genotype) error { return nil }); err == nil {
		t.Error("want an error for a database without a pages table")
	}
	if _, err := ReadDB(filepath.Join(t.TempDir(), "missing.sqlite"), func(*Genotype) error { return nil }); err == nil {
		t.Error("want an error for a missing file")
	}
	if err := os.WriteFile(path, []byte("not sqlite"), 0o600); err != nil {
		t.Fatal(err)
	}
	if _, err := ReadDB(path, func(*Genotype) error { return nil }); err == nil {
		t.Error("want an error for a file that is not SQLite")
	}
}

func TestTemplateAndParams(t *testing.T) {
	body, end, ok := template("x {{Genotypes|a=1}} {{genotype\n|a=1\n|b=[[x|y]] {{n|1|2}}\n}} tail", "Genotype")
	if !ok {
		t.Fatal("template not found")
	}
	p := params(body)
	if p["a"] != "1" || p["b"] != "[[x|y]] {{n|1|2}}" || len(p) != 2 {
		t.Errorf("params = %v", p)
	}
	if !strings.HasSuffix("x {{Genotypes|a=1}} {{genotype\n|a=1\n|b=[[x|y]] {{n|1|2}}\n}} tail"[:end], "}}") {
		t.Error("end is not after the closing braces")
	}
	if _, _, ok := template("{{Genotype|a=1", "Genotype"); ok {
		t.Error("an unclosed template should not match")
	}
}

func TestPlainText(t *testing.T) {
	for in, want := range map[string]string{
		"a [[b|c]] and [[d]]":                       "a c and d",
		"''x'' '''y'''":                             "x y",
		"see [http://x.org the site] or [http://y]": "see the site or",
		"a{{PMID|{{n|1}}}} b<ref>c</ref>":           "a bc",
		"  many \n\n spaces ":                       "many spaces",
	} {
		if got := plainText(in); got != want {
			t.Errorf("plainText(%q) = %q, want %q", in, got, want)
		}
	}
}

func TestTruncate(t *testing.T) {
	if got := truncate("short", 10); got != "short" {
		t.Errorf("got %q", got)
	}
	got := truncate(strings.Repeat("word ", 20), 22)
	if got != "word word word word…" {
		t.Errorf("got %q", got)
	}
	if got := truncate(strings.Repeat("é", 20), 11); !strings.HasSuffix(got, "é…") || len(got) > 14 {
		t.Errorf("multi-byte: %q", got)
	}
}
