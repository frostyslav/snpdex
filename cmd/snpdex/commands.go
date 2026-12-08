package main

import (
	"context"
	"errors"
	"flag"
	"fmt"
	"io"
	"net"
	"net/http"
	"os"
	"os/signal"
	"strconv"
	"strings"
	"syscall"
	"text/tabwriter"
	"time"

	"github.com/frostyslav/snpdex/internal/analysis"
	"github.com/frostyslav/snpdex/internal/catalog"
	"github.com/frostyslav/snpdex/internal/genome"
	"github.com/frostyslav/snpdex/internal/server"
	"github.com/frostyslav/snpdex/internal/store"
	"github.com/frostyslav/snpdex/internal/update"
)

type stringList []string

func (s *stringList) String() string     { return strings.Join(*s, ",") }
func (s *stringList) Set(v string) error { *s = append(*s, v); return nil }

// --- serve -----------------------------------------------------------------

func cmdServe(args []string, stdout, stderr io.Writer) error {
	fs := newFlagSet("serve", stderr)
	dir := dataDirFlag(fs)
	addr := fs.String("addr", envOr("SNPDEX_ADDR", "127.0.0.1:8080"), "address to listen on")
	ollamaURL := fs.String("ollama-url", envOr("OLLAMA_URL", "http://localhost:11434"), "Ollama server for AI explanations")
	maxMB := fs.Int64("max-upload-mb", 256, "largest raw data upload to accept, in MB")
	metrics := fs.Bool("metrics", false, "serve Prometheus metrics at /metrics")
	level := fs.String("log-level", envOr("SNPDEX_LOG_LEVEL", "info"), "debug, info, warn or error")
	urls := urlFlags(fs)
	var hosts stringList
	fs.Var(&hosts, "allowed-host", "accept this Host header besides localhost (repeatable; * accepts any)")
	if err := fs.Parse(args); err != nil {
		return err
	}
	if h := os.Getenv("SNPDEX_ALLOWED_HOSTS"); h != "" && len(hosts) == 0 {
		hosts = strings.Split(h, ",")
	}

	log := newLogger(stderr, *level)
	st, err := store.Open(*dir)
	if err != nil {
		return err
	}
	defer func() { _ = st.Close() }()
	ctx, stop := signal.NotifyContext(context.Background(), os.Interrupt, syscall.SIGTERM)
	defer stop()

	srv := server.New(ctx, server.Config{
		Addr:         *addr,
		Version:      version,
		DataDir:      *dir,
		OllamaURL:    *ollamaURL,
		UserAgent:    userAgent(),
		URLs:         urls(),
		MaxUpload:    *maxMB << 20,
		Metrics:      *metrics,
		AllowedHosts: hosts,
	}, st, log)

	ln, err := net.Listen("tcp", *addr)
	if err != nil {
		return err
	}
	host, port, _ := net.SplitHostPort(ln.Addr().String())
	if ip := net.ParseIP(host); ip != nil && !ip.IsLoopback() {
		log.Warn("listening beyond localhost: anyone who can reach this address can read your genome; snpdex has no login", "addr", ln.Addr().String())
	}
	snap := st.Snapshot(ctx)
	if snap.Err != nil {
		return snap.Err
	}
	log.Info("snpdex started", "version", version, "data_dir", *dir, "genome_snps", snap.Genome.Len(), "findings", len(snap.Findings))
	fmt.Fprintf(stdout, "Open http://%s in your browser\n", net.JoinHostPort(displayHost(host), port))
	return srv.Serve(ctx, ln)
}

func displayHost(h string) string {
	if h == "" || h == "0.0.0.0" || h == "::" {
		return "localhost"
	}
	return h
}

// --- import ----------------------------------------------------------------

func cmdImport(args []string, stdout, stderr io.Writer) error {
	fs := newFlagSet("import", stderr)
	dir := dataDirFlag(fs)
	if err := fs.Parse(reorder(args)); err != nil {
		return err
	}
	if fs.NArg() != 1 {
		return usageError("usage: snpdex import [--data-dir DIR] <raw data file>")
	}
	g, rep, err := genome.ParseFile(fs.Arg(0))
	if err != nil {
		printReport(stderr, rep)
		return err
	}
	db, err := store.OpenDB(*dir)
	if err != nil {
		return err
	}
	defer func() { _ = db.Close() }()
	if err := db.SaveGenome(context.Background(), g); err != nil {
		if store.IsBusy(err) {
			return errors.New("the database is busy, probably with an update; try again when it finishes")
		}
		return err
	}
	printReport(stdout, rep)
	fmt.Fprintf(stdout, "Saved to %s\n", db.Path())
	return nil
}

func printReport(w io.Writer, r *genome.Report) {
	if r == nil {
		return
	}
	if r.Format != genome.FormatUnknown {
		build := r.Build
		if build == "" {
			build = "build not stated"
		}
		fmt.Fprintf(w, "Detected %s (%s)\n", r.Format, build)
	}
	fmt.Fprintf(w, "Read %d rows, imported %d SNPs\n", r.Rows, r.Imported)
	for _, x := range []struct {
		n    int
		what string
	}{
		{r.NoCalls, "no-calls"},
		{r.Indels, "insertion/deletion calls"},
		{r.Duplicates, "duplicate rows ignored"},
		{r.Malformed, "unreadable rows skipped"},
		{r.InvalidAlleles, "unrecognized alleles treated as no-calls"},
		{r.NonRS, "IDs that are not rsIDs (kept)"},
	} {
		if x.n > 0 {
			fmt.Fprintf(w, "  %d %s\n", x.n, x.what)
		}
	}
	for _, warn := range r.Warnings {
		fmt.Fprintf(w, "  warning: %s\n", warn)
	}
}

// --- convert ---------------------------------------------------------------

func cmdConvert(args []string, stdout, stderr io.Writer) error {
	fs := newFlagSet("convert", stderr)
	out := fs.String("o", "", "output file (default: standard output)")
	dropMT := fs.Bool("drop-mt", false, "leave out mitochondrial calls (23andMe numbers them on hg19's chrM, not the rCRS)")
	header := fs.Bool("header", false, "write a comment line naming the columns")
	if err := fs.Parse(reorder(args)); err != nil {
		return err
	}
	if fs.NArg() != 1 {
		return usageError("usage: snpdex convert [-o FILE] [--drop-mt] [--header] <raw data file>")
	}
	g, rep, err := genome.ParseFile(fs.Arg(0))
	if err != nil {
		printReport(stderr, rep)
		return err
	}
	w := stdout
	if *out != "" {
		f, err := os.OpenFile(*out, os.O_WRONLY|os.O_CREATE|os.O_TRUNC, 0o600)
		if err != nil {
			return err
		}
		defer func() { _ = f.Close() }()
		w = f
	}
	if err := genome.WriteTSV(w, g, genome.TSVOptions{DropMT: *dropMT, Header: *header}); err != nil {
		return err
	}
	if *out != "" {
		printReport(stderr, rep)
		fmt.Fprintf(stderr, "Wrote %s\n", *out)
	}
	return nil
}

// reorder moves flags in front of positional arguments, so both
// "snpdex import --data-dir d file" and "snpdex import file --data-dir d" work.
func reorder(args []string) []string {
	var flags, pos []string
	for i := 0; i < len(args); i++ {
		a := args[i]
		if a == "--" {
			pos = append(pos, args[i+1:]...)
			break
		}
		if strings.HasPrefix(a, "-") && a != "-" {
			flags = append(flags, a)
			// A flag with a separate value: the next argument is its value.
			if !strings.Contains(a, "=") && needsValue(strings.TrimLeft(a, "-")) && i+1 < len(args) {
				i++
				flags = append(flags, args[i])
			}
			continue
		}
		pos = append(pos, a)
	}
	return append(flags, pos...)
}

// needsValue lists the flags that take a value, across all commands.
func needsValue(name string) bool {
	switch name {
	case "data-dir", "o", "addr", "ollama-url", "max-upload-mb", "log-level", "allowed-host", "top", "only":
		return true
	}
	// The --<id>-url and --<id>-file flag of every catalogue.
	for _, c := range catalog.All {
		if name == c.ID+"-url" || name == c.ID+"-file" {
			return true
		}
	}
	return false
}

// --- update ----------------------------------------------------------------

func cmdUpdate(args []string, stdout, stderr io.Writer) error {
	fs := newFlagSet("update", stderr)
	dir := dataDirFlag(fs)
	only := fs.String("only", "", "download only these catalogues, comma separated ("+strings.Join(catalog.IDs(), ", ")+"); the default is the selection made in the web interface")
	files := fileFlags(fs)
	urls := urlFlags(fs)
	if err := fs.Parse(reorder(args)); err != nil {
		return err
	}
	var sources []string
	if *only != "" {
		var err error
		if sources, err = catalog.Normalize(strings.Split(*only, ",")); err != nil {
			return usageError("--only: " + err.Error())
		}
	}

	db, err := store.OpenDB(*dir)
	if err != nil {
		return err
	}
	defer func() { _ = db.Close() }()
	ctx, stop := signal.NotifyContext(context.Background(), os.Interrupt, syscall.SIGTERM)
	defer stop()

	u := update.New(db, userAgent(), *dir)
	u.URLs = urls()
	if len(sources) == 0 {
		if sources, err = db.SelectedCatalogs(ctx); err != nil {
			return err
		}
		if len(sources) == 0 {
			return usageError("no catalogues are selected; select some in the web interface or use --only")
		}
	}
	var lastLine string
	err = u.Run(ctx, update.Options{Sources: sources, Files: files()}, func(p update.Progress) {
		line := progressLine(p)
		if line != "" && line != lastLine {
			lastLine = line
			fmt.Fprintln(stdout, line)
		}
	})
	if errors.Is(err, context.Canceled) {
		fmt.Fprintln(stdout, "Stopped. The stored data is unchanged for the source that was being updated.")
		return nil
	}
	return err
}

// urlFlags defines --<id>-url for every catalogue, with $SNPDEX_<ID>_URL as
// the default. The returned function gives the URLs that were set.
func urlFlags(fs *flag.FlagSet) func() map[string]string {
	vals := map[string]*string{}
	for _, c := range catalog.All {
		env := "SNPDEX_" + strings.ToUpper(c.ID) + "_URL"
		vals[c.ID] = fs.String(c.ID+"-url", os.Getenv(env), c.Name+" file to download instead of "+c.URL+" (or set $"+env+")")
	}
	return func() map[string]string {
		out := map[string]string{}
		for id, v := range vals {
			if *v != "" {
				out[id] = *v
			}
		}
		return out
	}
}

// fileFlags defines --<id>-file for every catalogue. The returned function
// gives the files that were set.
func fileFlags(fs *flag.FlagSet) func() map[string]string {
	vals := map[string]*string{}
	for _, c := range catalog.All {
		vals[c.ID] = fs.String(c.ID+"-file", "", "import this local copy of the "+c.Name+" file instead of downloading it")
	}
	return func() map[string]string {
		out := map[string]string{}
		for id, v := range vals {
			if *v != "" {
				out[id] = *v
			}
		}
		return out
	}
}

// progressLine prints at most one line per 10% of a download and per step.
func progressLine(p update.Progress) string {
	switch p.State {
	case "done":
		var parts []string
		for _, d := range p.Done {
			parts = append(parts, fmt.Sprintf("%s %s: %d records", d.Source, d.Version, d.Records))
		}
		return "Done. " + strings.Join(parts, "; ")
	case "running":
	default:
		return ""
	}
	switch p.Step {
	case "downloading":
		if p.Total > 0 {
			return fmt.Sprintf("%s: downloading, %d%% of %.0f MB", p.Source, p.Bytes*100/p.Total/10*10, float64(p.Total)/1e6)
		}
		return p.Source + ": downloading"
	case "importing":
		return p.Source + ": importing"
	}
	return ""
}

// --- stats -----------------------------------------------------------------

func cmdStats(args []string, stdout, stderr io.Writer) error {
	fs := newFlagSet("stats", stderr)
	dir := dataDirFlag(fs)
	top := fs.Int("top", 15, "number of findings to list")
	if err := fs.Parse(reorder(args)); err != nil {
		return err
	}
	st, err := store.Open(*dir)
	if err != nil {
		return err
	}
	defer func() { _ = st.Close() }()
	snap := st.Snapshot(context.Background())
	if snap.Err != nil {
		return snap.Err
	}
	if snap.Genome == nil {
		return errors.New("no genome imported yet: run \"snpdex import <file>\" first")
	}
	m := snap.Genome.Meta
	s := snap.Stats
	fmt.Fprintf(stdout, "Genome:    %d SNPs (%s %s), %d no-calls\n", s.GenomeSNPs, m.Format, m.Build, s.NoCalls)
	if len(snap.Sources) == 0 {
		fmt.Fprintln(stdout, "\nNo reference data yet. Run \"snpdex update\" to download the reference data.")
		return nil
	}
	for _, src := range snap.Sources {
		fmt.Fprintf(stdout, "Source:    %s %s, %d records\n", src.Name, src.Version, src.Records)
	}
	counts := fmt.Sprintf("%d ClinVar, %d ClinPGx, %d GWAS Catalog", s.ClinVar, s.ClinPGx, s.GWAS)
	if s.SNPedia > 0 {
		counts += fmt.Sprintf(", %d SNPedia", s.SNPedia)
	}
	fmt.Fprintf(stdout, "Findings:  %d (%s); %d pathogenic or likely pathogenic\n", s.Findings, counts, s.Attention)
	if s.Check.Checked > 0 {
		fmt.Fprintf(stdout, "Alleles:   %d of %d ClinVar sites have a base that ClinVar does not list\n", s.Check.Mismatches, s.Check.Checked)
	}
	if s.Check.GWASConverted+s.Check.GWASUnclear > 0 {
		fmt.Fprintf(stdout, "Strand:    %d GWAS risk alleles converted from the minus strand; %d left out because your genotype cannot tell the strand\n",
			s.Check.GWASConverted, s.Check.GWASUnclear)
	}
	if len(snap.Findings) == 0 || *top <= 0 {
		return nil
	}
	fmt.Fprintln(stdout)
	tw := tabwriter.NewWriter(stdout, 0, 4, 2, ' ', 0)
	fmt.Fprintln(tw, "SOURCE\tRSID\tGENE\tGENOTYPE\tFINDING\tDETAILS")
	for _, f := range snap.Findings[:min(*top, len(snap.Findings))] {
		details := f.Summary
		if f.Source == analysis.SourceClinPGx {
			details = strings.Join(f.Drugs, ", ") + ": " + f.Summary
		}
		if f.Source == analysis.SourceGWAS {
			details = f.Summary + " (p=" + f.PValue + ")"
		}
		if f.Source == analysis.SourceSNPedia {
			details = f.Summary + " (magnitude " + strconv.FormatFloat(f.Magnitude, 'f', -1, 64) + ")"
		}
		fmt.Fprintf(tw, "%s\t%s\t%s\t%s\t%s\t%s\n", f.Source, f.RSID, clip(f.Gene, 14), f.Genotype, f.Label, clip(details, 70))
	}
	return tw.Flush()
}

func clip(s string, n int) string {
	r := []rune(strings.Join(strings.Fields(s), " "))
	if len(r) > n {
		return string(r[:n-1]) + "\u2026"
	}
	return string(r)
}

// --- healthcheck -----------------------------------------------------------

func cmdHealthcheck(args []string, stdout, stderr io.Writer) error {
	fs := newFlagSet("healthcheck", stderr)
	addr := fs.String("addr", envOr("SNPDEX_ADDR", "127.0.0.1:8080"), "address of the running server")
	if err := fs.Parse(args); err != nil {
		return err
	}
	host, port, err := net.SplitHostPort(*addr)
	if err != nil {
		return err
	}
	if host == "" || host == "0.0.0.0" || host == "::" {
		host = "127.0.0.1"
	}
	c := &http.Client{Timeout: 5 * time.Second}
	res, err := c.Get("http://" + net.JoinHostPort(host, port) + "/api/health")
	if err != nil {
		return err
	}
	defer func() { _ = res.Body.Close() }()
	if res.StatusCode != http.StatusOK {
		return fmt.Errorf("server answered %s", res.Status)
	}
	fmt.Fprintln(stdout, "ok")
	return nil
}
