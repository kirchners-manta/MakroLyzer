"""Live, transient terminal status for lignin builds; never part of saved plans."""

from contextlib import contextmanager
from contextvars import ContextVar
import sys
from math import ceil
from threading import Event, Lock, Thread
from time import monotonic


_CURRENT = ContextVar('lignin_progress', default=None)


def report(message, *, force=True):
    """Publish a stage description to the active CLI/Python reporter, if any."""
    progress = _CURRENT.get()
    if progress is not None:
        progress.update(message, force=force)


def current_progress():
    """Return this run's reporter, or None for ordinary library calls."""
    return _CURRENT.get()


class BuildProgress:
    """Write flushed status lines and periodic heartbeats to stderr.

    Timings are wall-clock seconds. A rolling growth estimate uses recent time
    per added unit; it is deliberately not a whole-run ETA, because larger
    molecules, final relaxation and retries can take substantially longer.
    """

    def __init__(self, stream=None, interval=30):
        self.stream = sys.stderr if stream is None else stream
        self.interval = interval
        self.started = monotonic()
        self.last_write = self.started
        self.message = 'Starting'
        self.lock = Lock()
        self.stopped = Event()
        self.samples = []
        self.label = ''
        self.last_optimization = None

    def update(self, message, *, force=True):
        """Remember the current activity and print it, throttling frequent trials."""
        with self.lock:
            self.message = f'{self.label}{message}'
            if force or monotonic() - self.last_write >= 5:
                self._write()

    def _write(self):
        """Emit one complete line while holding the output lock."""
        now = monotonic()
        elapsed = int(now - self.started)
        print(f'[Lignin {elapsed // 60:02d}:{elapsed % 60:02d}] {self.message}',
              file=self.stream, flush=True)
        self.last_write = now

    def _heartbeat(self):
        """Repeat the latest activity during long operations until scope exit."""
        while not self.stopped.wait(self.interval):
            with self.lock:
                if monotonic() - self.last_write >= self.interval:
                    self._write()

    def optimization(self, stage, graph, *, movable_atoms=None, phase=None):
        """Report entry into UFF, including internal placement optimizations."""
        detail = (f'{len(graph)} atoms' if movable_atoms is None
                  else f'local, {movable_atoms}/{len(graph)} atoms movable')
        stage = f'{stage}/{phase}' if phase is not None else stage
        key = (self.activity, stage, movable_atoms)
        self.update(f'{self.activity} — UFF {stage}, {detail}',
                    force=key != self.last_optimization)
        self.last_optimization = key

    def begin_growth(self, units):
        """Reset timing samples for a fresh strand attempt (never mix retries)."""
        self.samples = []
        self.last_optimization = None
        self.total_units = units
        self.activity = f'Preparing seed for {units}-unit strand'
        self.update(self.activity)

    def growth_step(self, index, total, completed_units, incoming_units):
        """Describe placement; retain start time and unit count for timing."""
        self.step_started = monotonic()
        self.incoming_units = incoming_units
        self.activity = f'Growth step {index}/{total}'
        self.update(f'{self.activity}, {completed_units}/{self.total_units} units placed — placement',
                    force=index == 1)

    def end_step(self, completed_units):
        """Estimate remaining growth from up to three recent completed steps.

        This extrapolation does not model molecular-size scaling, so the display
        explicitly warns that later steps may be slower. No estimate is shown
        before three measured steps, or once only final relaxation remains.
        """
        self.samples.append((monotonic() - self.step_started, self.incoming_units))
        remaining = self.total_units - completed_units
        if len(self.samples) >= 3 and remaining:
            recent = self.samples[-3:]
            seconds = remaining * sum(t for t, _ in recent) / sum(n for _, n in recent)
            duration = (f'{max(1, ceil(seconds))} s' if seconds < 120
                        else f'{ceil(seconds / 60)} min')
            self.update(f'{self.activity} — {completed_units}/{self.total_units} units placed; '
                        f'rough growth remaining ~{duration} '
                        '(later steps may be slower; excludes final UFF/retries)')

    @contextmanager
    def active(self):
        """Scope status, optimizer observation and heartbeat cleanup to one run."""
        from MakroLyzer.builder_modules.globalHelpers import optimization_observer
        token = _CURRENT.set(self)
        self.activity = 'Starting'
        thread = Thread(target=self._heartbeat, name='lignin-progress', daemon=True)
        thread.start()
        try:
            with optimization_observer(self.optimization):
                yield self
        finally:
            self.stopped.set()
            thread.join()
            _CURRENT.reset(token)
