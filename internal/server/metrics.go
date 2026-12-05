package server

import (
	"fmt"
	"io"
	"sort"
	"strings"
	"sync"
	"time"
)

// metrics is a small Prometheus text-format exporter. It avoids the client
// library to keep the binary dependency-free.
type metrics struct {
	mu       sync.Mutex
	requests map[string]uint64 // method|route|status
	buckets  map[string][]uint64
	sums     map[string]float64
	counts   map[string]uint64
}

var latencyBuckets = []float64{0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1, 2.5, 5, 10}

func newMetrics() *metrics {
	return &metrics{
		requests: map[string]uint64{},
		buckets:  map[string][]uint64{},
		sums:     map[string]float64{},
		counts:   map[string]uint64{},
	}
}

func (m *metrics) observe(method, route string, status int, d time.Duration) {
	m.mu.Lock()
	defer m.mu.Unlock()
	m.requests[fmt.Sprintf("%s|%s|%d", method, route, status)]++
	key := method + "|" + route
	b := m.buckets[key]
	if b == nil {
		b = make([]uint64, len(latencyBuckets))
		m.buckets[key] = b
	}
	sec := d.Seconds()
	for i, le := range latencyBuckets {
		if sec <= le {
			b[i]++
		}
	}
	m.sums[key] += sec
	m.counts[key]++
}

func esc(s string) string {
	return strings.NewReplacer(`\`, `\\`, `"`, `\"`, "\n", `\n`).Replace(s)
}

// gauge is a point-in-time value written alongside the request metrics.
type gauge struct {
	name, help string
	value      float64
}

func (m *metrics) write(w io.Writer, gauges []gauge) {
	m.mu.Lock()
	defer m.mu.Unlock()

	fmt.Fprintln(w, "# HELP snpdex_http_requests_total HTTP requests by method, route and status.")
	fmt.Fprintln(w, "# TYPE snpdex_http_requests_total counter")
	keys := make([]string, 0, len(m.requests))
	for k := range m.requests {
		keys = append(keys, k)
	}
	sort.Strings(keys)
	for _, k := range keys {
		p := strings.SplitN(k, "|", 3)
		fmt.Fprintf(w, "snpdex_http_requests_total{method=\"%s\",route=\"%s\",status=\"%s\"} %d\n", esc(p[0]), esc(p[1]), p[2], m.requests[k])
	}

	fmt.Fprintln(w, "# HELP snpdex_http_request_duration_seconds HTTP request latency.")
	fmt.Fprintln(w, "# TYPE snpdex_http_request_duration_seconds histogram")
	keys = keys[:0]
	for k := range m.buckets {
		keys = append(keys, k)
	}
	sort.Strings(keys)
	for _, k := range keys {
		p := strings.SplitN(k, "|", 2)
		lbl := fmt.Sprintf("method=\"%s\",route=\"%s\"", esc(p[0]), esc(p[1]))
		for i, le := range latencyBuckets {
			fmt.Fprintf(w, "snpdex_http_request_duration_seconds_bucket{%s,le=\"%g\"} %d\n", lbl, le, m.buckets[k][i])
		}
		fmt.Fprintf(w, "snpdex_http_request_duration_seconds_bucket{%s,le=\"+Inf\"} %d\n", lbl, m.counts[k])
		fmt.Fprintf(w, "snpdex_http_request_duration_seconds_sum{%s} %g\n", lbl, m.sums[k])
		fmt.Fprintf(w, "snpdex_http_request_duration_seconds_count{%s} %d\n", lbl, m.counts[k])
	}
	for _, g := range gauges {
		fmt.Fprintf(w, "# HELP %s %s\n# TYPE %s gauge\n%s %g\n", g.name, g.help, g.name, g.name, g.value)
	}
}
