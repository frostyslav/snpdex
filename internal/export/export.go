// Package export writes findings as CSV, XLSX or JSON.
package export

import (
	"archive/zip"
	"bufio"
	"encoding/csv"
	"encoding/json"
	"encoding/xml"
	"fmt"
	"io"
	"strconv"
	"strings"

	"github.com/frostyslav/snpdex/internal/analysis"
)

// Header names the exported columns, in order.
var Header = []string{
	"Source", "rsID", "Gene", "Chromosome", "Position", "Your genotype", "Finding", "Zygosity",
	"Conditions, drugs or traits", "Details", "Review stars", "Rare variant", "Link",
}

type cell struct {
	text string
	num  *float64
}

func num(v float64) cell { return cell{num: &v} }

func sourceName(s string) string {
	switch s {
	case analysis.SourceClinPGx:
		return "ClinPGx"
	case analysis.SourceGWAS:
		return "GWAS Catalog"
	case analysis.SourceSNPedia:
		return "SNPedia"
	}
	return "ClinVar"
}

func row(f *analysis.Finding) []cell {
	what := strings.Join(f.Conditions, "; ")
	details := clinvarDetails(f)
	stars := num(float64(f.Stars))
	rare := cell{text: yesNo(f.Rare)}
	switch f.Source {
	case analysis.SourceClinPGx:
		what = strings.Join(f.Drugs, "; ")
		details = f.Summary
		stars, rare = cell{}, cell{}
	case analysis.SourceGWAS:
		what = f.Summary
		details = gwasDetails(f)
		stars, rare = cell{}, cell{}
	case analysis.SourceSNPedia:
		what = f.Summary
		details = snpediaDetails(f)
		stars, rare = cell{}, cell{}
	}
	return []cell{
		{text: sourceName(f.Source)},
		{text: f.RSID},
		{text: f.Gene},
		{text: f.Chromosome},
		num(float64(f.Position)),
		{text: f.Genotype},
		{text: f.Label},
		{text: f.Zygosity},
		{text: what},
		{text: details},
		stars,
		rare,
		{text: f.URL},
	}
}

// gwasDetails summarizes the evidence of a GWAS Catalog association, for
// example "risk allele G, p=4E-12, effect 1.2 [1.1-1.3], 3 studies; Doe J, Nature, 2017".
func gwasDetails(f *analysis.Finding) string {
	allele := "risk allele " + f.RiskAllele
	if f.Strand == "converted" {
		allele += " (reported as " + f.ReportedAllele + " on the minus strand)"
	}
	parts := []string{allele, "p=" + f.PValue}
	if f.Effect != "" {
		parts = append(parts, "effect "+f.Effect)
	}
	parts = append(parts, strconv.Itoa(f.Studies)+" "+plural(f.Studies, "study", "studies"))
	out := strings.Join(parts, ", ")
	if f.Citation != "" {
		out += "; " + f.Citation
	}
	if len(f.TraitCategories) > 0 {
		out += "; category: " + strings.Join(f.TraitCategories, ", ")
	}
	return out
}

// snpediaDetails summarizes a SNPedia rating, for example
// "magnitude 2.2, Bad; strand converted (SNPedia: C/T on the minus strand, from SNPedia's orientation)".
// SNPedia text is CC BY-NC-SA 3.0.
func snpediaDetails(f *analysis.Finding) string {
	parts := []string{"magnitude " + strconv.FormatFloat(f.Magnitude, 'f', -1, 64)}
	if f.Repute != "" {
		parts = append(parts, f.Repute)
	}
	out := strings.Join(parts, ", ")
	if f.Strand == "converted" {
		out += "; strand converted (SNPedia writes " + f.ReportedGenotype + " on the minus strand; decided from " + basisText(f.StrandBasis) + ")"
	} else if f.StrandBasis == "assumed" {
		out += "; SNPedia gives no strand, plus strand assumed"
	}
	return out + "; source: SNPedia, CC BY-NC-SA 3.0"
}

func basisText(basis string) string {
	if basis == "clinvar" {
		return "ClinVar's alleles"
	}
	return "SNPedia's orientation"
}

// clinvarDetails gives the review status, then the inheritance and ClinGen's
// verdict when those catalogues were downloaded, for example
// "criteria provided, single submitter; Autosomal recessive, carrier; ClinGen: HBB Definitive".
func clinvarDetails(f *analysis.Finding) string {
	parts := []string{f.ReviewStatus}
	if len(f.Inheritance) > 0 {
		inh := strings.Join(f.Inheritance, ", ")
		switch f.Implication {
		case analysis.ImplCarrier:
			inh += ", one copy: carrier"
		case analysis.ImplMayBeAffected:
			inh += ", may be affected"
		}
		parts = append(parts, inh)
	}
	for _, v := range f.Validity {
		parts = append(parts, "ClinGen: "+v.Gene+" "+v.Classification)
	}
	var out []string
	for _, p := range parts {
		if p != "" {
			out = append(out, p)
		}
	}
	return strings.Join(out, "; ")
}

func plural(n int, one, many string) string {
	if n == 1 {
		return one
	}
	return many
}

func yesNo(b bool) string {
	if b {
		return "yes"
	}
	return "no"
}

// safeText stops spreadsheet programs from running text as a formula. A cell
// that starts with one of these characters gets a leading apostrophe.
func safeText(s string) string {
	if s != "" && strings.ContainsRune("=+-@\t\r", rune(s[0])) {
		return "'" + s
	}
	return s
}

// WriteCSV writes findings as CSV with a UTF-8 byte order mark, so Excel reads
// non-ASCII text correctly.
func WriteCSV(w io.Writer, rs []analysis.Finding) error {
	if _, err := io.WriteString(w, "\ufeff"); err != nil {
		return err
	}
	cw := csv.NewWriter(w)
	if err := cw.Write(Header); err != nil {
		return err
	}
	for i := range rs {
		cells := row(&rs[i])
		rec := make([]string, len(cells))
		for j, c := range cells {
			if c.num != nil {
				rec[j] = strconv.FormatFloat(*c.num, 'f', -1, 64)
			} else {
				rec[j] = safeText(c.text)
			}
		}
		if err := cw.Write(rec); err != nil {
			return err
		}
	}
	cw.Flush()
	return cw.Error()
}

// WriteJSON writes findings as an indented JSON array.
func WriteJSON(w io.Writer, rs []analysis.Finding) error {
	if rs == nil {
		rs = []analysis.Finding{}
	}
	enc := json.NewEncoder(w)
	enc.SetIndent("", "  ")
	return enc.Encode(rs)
}

func colName(i int) string {
	name := ""
	for i++; i > 0; i = (i - 1) / 26 {
		name = string(rune('A'+(i-1)%26)) + name
	}
	return name
}

// xmlText escapes s for XML and drops characters XML 1.0 forbids.
func xmlText(s string) string {
	var b strings.Builder
	for _, r := range s {
		if r == '\t' || r == '\n' || r == '\r' || (r >= 0x20 && r <= 0xD7FF) || (r >= 0xE000 && r <= 0xFFFD) || r >= 0x10000 {
			b.WriteRune(r)
		}
	}
	var out strings.Builder
	_ = xml.EscapeText(&out, []byte(b.String()))
	return out.String()
}

const (
	contentTypes = `<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/><Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/><Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/><Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/></Types>`
	rootRels = `<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/></Relationships>`
	workbook = `<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets><sheet name="Findings" sheetId="1" r:id="rId1"/></sheets></workbook>`
	workbookRels = `<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/><Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/></Relationships>`
	styles = `<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><fonts count="2"><font><sz val="11"/><name val="Calibri"/></font><font><b/><sz val="11"/><name val="Calibri"/></font></fonts><fills count="2"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill></fills><borders count="1"><border><left/><right/><top/><bottom/><diagonal/></border></borders><cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs><cellXfs count="2"><xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"/><xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyFont="1"/></cellXfs><cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles></styleSheet>`
)

// WriteXLSX writes findings as an Excel workbook with a bold, frozen header row
// and a filter. Text is stored as plain strings, never as formulas.
func WriteXLSX(w io.Writer, rs []analysis.Finding) error {
	zw := zip.NewWriter(w)
	for _, f := range []struct{ name, body string }{
		{"[Content_Types].xml", contentTypes},
		{"_rels/.rels", rootRels},
		{"xl/workbook.xml", workbook},
		{"xl/_rels/workbook.xml.rels", workbookRels},
		{"xl/styles.xml", styles},
	} {
		fw, err := zw.Create(f.name)
		if err != nil {
			return err
		}
		if _, err := io.WriteString(fw, f.body); err != nil {
			return err
		}
	}

	sw, err := zw.Create("xl/worksheets/sheet1.xml")
	if err != nil {
		return err
	}
	bw := bufio.NewWriter(sw)
	last := colName(len(Header)-1) + strconv.Itoa(len(rs)+1)
	fmt.Fprintf(bw, `<?xml version="1.0" encoding="UTF-8" standalone="yes"?>`+
		`<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">`+
		`<sheetViews><sheetView workbookViewId="0"><pane ySplit="1" topLeftCell="A2" activePane="bottomLeft" state="frozen"/></sheetView></sheetViews>`+
		`<cols><col min="1" max="6" width="13" customWidth="1"/><col min="7" max="8" width="18" customWidth="1"/><col min="9" max="10" width="50" customWidth="1"/><col min="11" max="12" width="12" customWidth="1"/><col min="13" max="13" width="40" customWidth="1"/></cols>`+
		`<sheetData>`)
	fmt.Fprint(bw, `<row r="1">`)
	for j, h := range Header {
		fmt.Fprintf(bw, `<c r="%s1" s="1" t="inlineStr"><is><t>%s</t></is></c>`, colName(j), xmlText(h))
	}
	fmt.Fprint(bw, `</row>`)
	for i := range rs {
		r := i + 2
		fmt.Fprintf(bw, `<row r="%d">`, r)
		for j, c := range row(&rs[i]) {
			ref := colName(j) + strconv.Itoa(r)
			if c.num != nil {
				fmt.Fprintf(bw, `<c r="%s"><v>%s</v></c>`, ref, strconv.FormatFloat(*c.num, 'f', -1, 64))
			} else if c.text != "" {
				fmt.Fprintf(bw, `<c r="%s" t="inlineStr"><is><t xml:space="preserve">%s</t></is></c>`, ref, xmlText(c.text))
			}
		}
		fmt.Fprint(bw, `</row>`)
	}
	fmt.Fprintf(bw, `</sheetData><autoFilter ref="A1:%s"/></worksheet>`, last)
	if err := bw.Flush(); err != nil {
		return err
	}
	return zw.Close()
}
