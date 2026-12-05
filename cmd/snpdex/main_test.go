package main

import (
	"bytes"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

func runCLI(t *testing.T, args ...string) (code int, out, errOut string) {
	t.Helper()
	var o, e bytes.Buffer
	code = run(args, &o, &e)
	return code, o.String(), e.String()
}

const sample = "# 23andMe\n# build 37\nrs1\t1\t100\tAG\nrs2\tMT\t5\tCC\nrs3\t2\t50\t--\n"

func TestImportThenStats(t *testing.T) {
	dir := t.TempDir()
	raw := filepath.Join(dir, "raw.txt")
	if err := os.WriteFile(raw, []byte(sample), 0o600); err != nil {
		t.Fatal(err)
	}
	data := filepath.Join(dir, "data")

	// Flags may come before or after the file name.
	for _, args := range [][]string{{"import", "--data-dir", data, raw}, {"import", raw, "--data-dir", data}} {
		if code, out, errOut := runCLI(t, args...); code != 0 || !strings.Contains(out, "imported 3 SNPs") {
			t.Fatalf("%v: code=%d out=%q err=%q", args, code, out, errOut)
		}
	}
	code, out, _ := runCLI(t, "stats", "--data-dir", data)
	if code != 0 || !strings.Contains(out, "No reference data yet") {
		t.Fatalf("stats before update: code=%d\n%s", code, out)
	}

	// Reference data from local files, the offline path.
	vcf := filepath.Join(dir, "clinvar.vcf")
	if err := os.WriteFile(vcf, []byte("##fileDate=20261129\n##reference=GRCh37\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"+
		"1\t100\t42\tA\tG\t.\t.\tCLNDN=Test_condition;CLNREVSTAT=reviewed_by_expert_panel;CLNSIG=Pathogenic;GENEINFO=TST:1;RS=1\n"), 0o600); err != nil {
		t.Fatal(err)
	}
	code, out, errOut := runCLI(t, "update", "--data-dir", data, "--only", "clinvar", "--clinvar-file", vcf)
	if code != 0 || !strings.Contains(out, "clinvar 2026-11-29: 1 records") {
		t.Fatalf("update: code=%d out=%q err=%q", code, out, errOut)
	}
	code, out, _ = runCLI(t, "stats", "--data-dir", data)
	if code != 0 || !strings.Contains(out, "1 pathogenic or likely pathogenic") || !strings.Contains(out, "Test condition") || !strings.Contains(out, "A/G") {
		t.Errorf("stats: code=%d\n%s", code, out)
	}
}

func TestConvertWritesSortedTSV(t *testing.T) {
	raw := filepath.Join(t.TempDir(), "raw.txt")
	if err := os.WriteFile(raw, []byte(sample), 0o600); err != nil {
		t.Fatal(err)
	}
	code, out, _ := runCLI(t, "convert", "--drop-mt", raw)
	if code != 0 || out != "rs1\t1\t100\tAG\nrs3\t2\t50\t--\n" {
		t.Errorf("code=%d out=%q", code, out)
	}
	if _, out, _ := runCLI(t, "convert", raw); !strings.HasSuffix(out, "rs2\tMT\t5\tCC\n") {
		t.Errorf("MT should be kept by default: %q", out)
	}
}

func TestUsageErrors(t *testing.T) {
	for _, args := range [][]string{{}, {"nope"}, {"import"}, {"crawl"}, {"update", "--only", "snpedia"}} {
		if code, _, _ := runCLI(t, args...); code != 2 {
			t.Errorf("%v: code %d, want 2", args, code)
		}
	}
	if code, _, _ := runCLI(t, "import", "/no/such/file"); code != 1 {
		t.Errorf("missing file should exit 1, got %d", code)
	}
	if code, out, _ := runCLI(t, "version"); code != 0 || !strings.HasPrefix(out, "snpdex ") {
		t.Errorf("version: %d %q", code, out)
	}
}
