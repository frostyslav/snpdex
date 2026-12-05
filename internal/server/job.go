package server

import (
	"context"
	"errors"
	"sync"

	"github.com/frostyslav/snpdex/internal/update"
)

var errUpdateRunning = errors.New("an update is already running")

// updateJob runs at most one reference data update in the background.
type updateJob struct {
	s *Server

	mu       sync.Mutex
	active   bool
	cancel   context.CancelFunc
	progress update.Progress
}

func newUpdateJob(s *Server) *updateJob {
	return &updateJob{s: s, progress: update.Progress{State: "idle"}}
}

func (j *updateJob) running() bool {
	j.mu.Lock()
	defer j.mu.Unlock()
	return j.active
}

func (j *updateJob) status() update.Progress {
	j.mu.Lock()
	defer j.mu.Unlock()
	return j.progress
}

func (j *updateJob) start(opt update.Options) error {
	j.mu.Lock()
	defer j.mu.Unlock()
	if j.active {
		return errUpdateRunning
	}
	ctx, cancel := context.WithCancel(j.s.baseCtx)
	j.active, j.cancel = true, cancel
	j.progress = update.Progress{State: "running", Total: -1}
	u := j.s.newUpdater()
	go func() {
		defer cancel()
		err := u.Run(ctx, opt, func(p update.Progress) {
			j.mu.Lock()
			j.progress = p
			j.mu.Unlock()
		})
		switch {
		case err == nil:
			j.s.log.Info("reference data updated")
		case errors.Is(err, context.Canceled):
			j.s.log.Info("update cancelled")
		default:
			j.s.log.Error("update failed", "err", err)
		}
		j.s.store.Invalidate()
		j.mu.Lock()
		j.active = false
		j.mu.Unlock()
	}()
	return nil
}

func (j *updateJob) stop() {
	j.mu.Lock()
	cancel := j.cancel
	j.mu.Unlock()
	if cancel != nil {
		cancel()
	}
}
