// Package clinvar reads NCBI ClinVar's VCF release and keeps the records a
// person can act on: pathogenic, risk and drug-response classifications of
// single-nucleotide variants that have an rsID.
//
// ClinVar data is provided by NCBI without restrictions on use. NCBI asks for
// attribution: https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/
package clinvar

import (
	"bufio"
	"errors"
	"fmt"
	"io"
	"strconv"
	"strings"
)

// Class is the kind of finding a ClinVar classification represents.
type Class string

// Classes, from most to least important.
const (
	Pathogenic       Class = "pathogenic"
	LikelyPathogenic Class = "likely_pathogenic"
	Conflicting      Class = "conflicting" // conflicting, with at least one pathogenic submission
	Risk             Class = "risk"        // risk factor, risk allele, association, low penetrance
	DrugResponse     Class = "drug_response"
	Protective       Class = "protective"
	Other            Class = "other"
)

// Classes lists every class in display order.
var Classes = []Class{Pathogenic, LikelyPathogenic, Conflicting, Risk, DrugResponse, Protective, Other}

// Label is the human-readable name of a class.
func (c Class) Label() string {
	switch c {
	case Pathogenic:
		return "Pathogenic"
	case LikelyPathogenic:
		return "Likely pathogenic"
	case Conflicting:
		return "Conflicting"
	case Risk:
		return "Risk factor"
	case DrugResponse:
		return "Drug response"
	case Protective:
		return "Protective"
	}
	return "Other"
}

// Record is one ClinVar variant. Alleles are on the plus strand of the
// assembly named in the file header.
type Record struct {
	VariationID  int64
	RSID         string // lowercase, for example "rs334"
	Chrom        string
	Pos          int
	Ref, Alt     string
	Genes        []string
	Significance string // ClinVar's wording, for example "Pathogenic/Likely pathogenic"
	Class        Class
	ReviewStatus string // ClinVar's wording, for example "criteria provided, single submitter"
	Stars        int    // review status as ClinVar's 0-4 gold stars
	Conditions   []string
	// ConditionIDs holds the database IDs of each condition, in the same order
	// as Conditions, for example ["MedGen:C0035334", "MONDO:MONDO:0019200"].
	ConditionIDs [][]string
	MaxAF        float64 // highest population allele frequency reported, if HasAF
	HasAF        bool
}

// Header holds the release metadata from the VCF header.
type Header struct {
	FileDate  string // for example "2026-11-29"
	Reference string // for example "GRCh37"
}

// Counts summarizes a parse.
type Counts struct {
	Records int // data lines read
	Kept    int // records passed to the callback
}

// Parse reads a ClinVar VCF (uncompressed) and calls fn for each record worth
// keeping. It returns the header and counts even when fn fails.
func Parse(r io.Reader, fn func(*Record) error) (Header, Counts, error) {
	var h Header
	var c Counts
	br := bufio.NewReaderSize(r, 1<<20)
	sawHeader := false
	for {
		line, err := br.ReadString('\n')
		if len(line) > 0 {
			line = strings.TrimRight(line, "\r\n")
			switch {
			case strings.HasPrefix(line, "##"):
				if v, ok := strings.CutPrefix(line, "##fileDate="); ok {
					h.FileDate = normalizeDate(v)
				} else if v, ok := strings.CutPrefix(line, "##reference="); ok {
					h.Reference = v
				}
			case strings.HasPrefix(line, "#CHROM"):
				sawHeader = true
			case line != "":
				if !sawHeader {
					return h, c, errors.New("clinvar: data before the #CHROM header line; is this a VCF file?")
				}
				c.Records++
				rec, ok := parseLine(line)
				if ok {
					c.Kept++
					if ferr := fn(rec); ferr != nil {
						return h, c, ferr
					}
				}
			}
		}
		if err != nil {
			if errors.Is(err, io.EOF) {
				break
			}
			return h, c, fmt.Errorf("clinvar: reading: %w", err)
		}
	}
	if !sawHeader {
		return h, c, errors.New("clinvar: no #CHROM header line; is this a VCF file?")
	}
	return h, c, nil
}

// normalizeDate turns "20261129" into "2026-11-29" and leaves other forms alone.
func normalizeDate(s string) string {
	if len(s) == 8 {
		if _, err := strconv.Atoi(s); err == nil {
			return s[:4] + "-" + s[4:6] + "-" + s[6:]
		}
	}
	return s
}

func isBase(s string) bool {
	return len(s) == 1 && strings.ContainsAny(s, "ACGT")
}

// parseLine reads one data line. It reports false for records that are not
// single-nucleotide variants with an rsID and a kept classification.
func parseLine(line string) (*Record, bool) {
	f := strings.SplitN(line, "\t", 9)
	if len(f) < 8 {
		return nil, false
	}
	ref, alt := strings.ToUpper(f[3]), strings.ToUpper(f[4])
	if !isBase(ref) || !isBase(alt) || ref == alt {
		return nil, false
	}
	info := parseInfo(f[7])
	rs := info["RS"]
	if rs == "" || strings.Contains(rs, ",") {
		return nil, false
	}
	class, ok := Classify(info["CLNSIG"], info["CLNSIGCONF"])
	if !ok {
		return nil, false
	}
	pos, err := strconv.Atoi(f[1])
	if err != nil {
		return nil, false
	}
	id, err := strconv.ParseInt(f[2], 10, 64)
	if err != nil {
		return nil, false
	}
	rec := &Record{
		VariationID:  id,
		RSID:         "rs" + rs,
		Chrom:        normalizeChrom(f[0]),
		Pos:          pos,
		Ref:          ref,
		Alt:          alt,
		Genes:        genes(info["GENEINFO"]),
		Significance: words(info["CLNSIG"]),
		Class:        class,
		ReviewStatus: words(info["CLNREVSTAT"]),
		Stars:        Stars(info["CLNREVSTAT"]),
	}
	rec.Conditions, rec.ConditionIDs = conditions(info["CLNDN"], info["CLNDISDB"])
	for _, k := range []string{"AF_ESP", "AF_EXAC", "AF_TGP"} {
		if v, err := strconv.ParseFloat(info[k], 64); err == nil {
			if !rec.HasAF || v > rec.MaxAF {
				rec.MaxAF, rec.HasAF = v, true
			}
		}
	}
	return rec, true
}

func parseInfo(s string) map[string]string {
	m := make(map[string]string, 24)
	for _, kv := range strings.Split(s, ";") {
		k, v, _ := strings.Cut(kv, "=")
		m[k] = v
	}
	return m
}

func normalizeChrom(c string) string {
	c = strings.TrimPrefix(c, "chr")
	if c == "M" {
		return "MT"
	}
	return c
}

// unescape reverses VCF's percent-encoding of reserved characters.
var unescape = strings.NewReplacer("%3A", ":", "%3B", ";", "%3D", "=", "%25", "%", "%2C", ",", "%0D", "", "%0A", " ", "%09", " ")

// words turns ClinVar's "Likely_pathogenic" into "Likely pathogenic".
func words(s string) string {
	return strings.TrimSpace(strings.ReplaceAll(unescape.Replace(s), "_", " "))
}

func genes(s string) []string {
	if s == "" {
		return nil
	}
	var out []string
	for _, pair := range strings.Split(s, "|") {
		if sym, _, _ := strings.Cut(pair, ":"); sym != "" {
			out = append(out, sym)
		}
	}
	return out
}

// conditions splits CLNDN, the condition names, and CLNDISDB, the database IDs
// of the same conditions, which are lists with one entry per condition. It
// drops unnamed conditions and repeated names. The IDs are nil when the two
// lists do not line up.
func conditions(names, dbs string) ([]string, [][]string) {
	nameList := strings.Split(names, "|")
	var dbList []string
	if dbs != "" {
		dbList = strings.Split(dbs, "|")
	}
	aligned := len(dbList) == len(nameList)
	var out []string
	var ids [][]string
	seen := map[string]bool{}
	for i, c := range nameList {
		c = words(c)
		switch strings.ToLower(c) {
		case "", "not provided", "not specified", "see cases":
			continue
		}
		if seen[c] {
			continue
		}
		seen[c] = true
		out = append(out, c)
		var entry []string
		if aligned {
			for _, id := range strings.Split(dbList[i], ",") {
				if id = strings.TrimSpace(id); id != "" {
					entry = append(entry, id)
				}
			}
		}
		ids = append(ids, entry)
	}
	return out, ids
}

// Stars converts a ClinVar review status to its 0-4 gold stars, following
// https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/
func Stars(revstat string) int {
	switch strings.ToLower(strings.TrimSpace(strings.ReplaceAll(revstat, "_", " "))) {
	case "practice guideline":
		return 4
	case "reviewed by expert panel":
		return 3
	case "criteria provided, multiple submitters, no conflicts":
		return 2
	case "criteria provided, single submitter", "criteria provided, conflicting classifications":
		return 1
	}
	return 0
}

// Classify maps a ClinVar CLNSIG value to a Class. conf is CLNSIGCONF, which
// lists the submitted classifications of a conflicting record. It reports
// false for classifications that are not kept: benign, likely benign,
// uncertain significance and unclassified records.
func Classify(clnsig, conf string) (Class, bool) {
	terms := map[string]bool{}
	for _, part := range strings.FieldsFunc(strings.ToLower(clnsig), func(r rune) bool { return r == '|' || r == '/' }) {
		terms[strings.TrimSpace(part)] = true
	}
	switch {
	case terms["pathogenic"]:
		return Pathogenic, true
	case terms["likely_pathogenic"]:
		return LikelyPathogenic, true
	}
	for t := range terms {
		if strings.HasPrefix(t, "conflicting") && hasPathogenicSubmission(conf) {
			return Conflicting, true
		}
	}
	for _, t := range []string{"pathogenic,_low_penetrance", "likely_pathogenic,_low_penetrance", "risk_factor",
		"established_risk_allele", "likely_risk_allele", "uncertain_risk_allele", "association", "affects"} {
		if terms[t] {
			return Risk, true
		}
	}
	switch {
	case terms["drug_response"], terms["confers_sensitivity"]:
		return DrugResponse, true
	case terms["protective"]:
		return Protective, true
	case terms["other"]:
		return Other, true
	}
	return "", false
}

// hasPathogenicSubmission reports whether a CLNSIGCONF value, such as
// "Pathogenic_(2)|Uncertain_significance_(1)", includes a pathogenic or
// likely pathogenic submission.
func hasPathogenicSubmission(conf string) bool {
	for _, part := range strings.Split(strings.ToLower(conf), "|") {
		p := strings.TrimSpace(part)
		if strings.HasPrefix(p, "pathogenic") || strings.HasPrefix(p, "likely_pathogenic") {
			return true
		}
	}
	return false
}
