//! Wall-clock and per-thread CPU time of evaluation stages.
//!
//! The CPU time is that of the calling thread, read with
//! `clock_gettime(CLOCK_THREAD_CPUTIME_ID)` on Linux (a few hundred nanoseconds, cheap
//! enough for millisecond stages) and unavailable elsewhere.

use std::time::{Duration, Instant};

/// Wall-clock and CPU time of one stage.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct StageTime {
    /// Elapsed wall-clock time.
    pub wall: Duration,
    /// CPU time consumed by the executing thread, if the platform reports it.
    pub cpu: Option<Duration>,
}

impl StageTime {
    /// Sum of two stages.
    pub fn plus(self, other: StageTime) -> StageTime {
        StageTime {
            wall: self.wall + other.wall,
            cpu: match (self.cpu, other.cpu) {
                (Some(a), Some(b)) => Some(a + b),
                (Some(a), None) | (None, Some(a)) => Some(a),
                (None, None) => None,
            },
        }
    }

    /// CPU seconds, or wall seconds where CPU time is unavailable.
    pub fn cpu_seconds(&self) -> f64 {
        self.cpu.unwrap_or(self.wall).as_secs_f64()
    }
}

/// A running measurement.
pub(crate) struct Stopwatch {
    wall: Instant,
    cpu: Option<Duration>,
}

impl Stopwatch {
    /// Start measuring on the calling thread.
    pub(crate) fn start() -> Self {
        Self {
            wall: Instant::now(),
            cpu: thread_cpu_time(),
        }
    }

    /// Time since the start; must be called on the starting thread.
    pub(crate) fn stop(&self) -> StageTime {
        StageTime {
            wall: self.wall.elapsed(),
            cpu: match (self.cpu, thread_cpu_time()) {
                (Some(start), Some(end)) => end.checked_sub(start),
                _ => None,
            },
        }
    }
}

#[cfg(target_os = "linux")]
#[repr(C)]
struct Timespec {
    seconds: i64,
    nanoseconds: i64,
}

#[cfg(target_os = "linux")]
unsafe extern "C" {
    fn clock_gettime(clock: i32, time: *mut Timespec) -> i32;
}

/// CPU time of the calling thread.
#[cfg(target_os = "linux")]
pub fn thread_cpu_time() -> Option<Duration> {
    const CLOCK_THREAD_CPUTIME_ID: i32 = 3;
    let mut time = Timespec {
        seconds: 0,
        nanoseconds: 0,
    };
    // SAFETY: clock_gettime writes one timespec through a valid pointer; the layout of
    // `Timespec` matches `struct timespec` on 64-bit Linux.
    let status = unsafe { clock_gettime(CLOCK_THREAD_CPUTIME_ID, &mut time) };
    (status == 0 && time.seconds >= 0 && time.nanoseconds >= 0)
        .then(|| Duration::new(time.seconds as u64, time.nanoseconds as u32))
}

/// CPU time of the calling thread (unavailable on this platform).
#[cfg(not(target_os = "linux"))]
pub fn thread_cpu_time() -> Option<Duration> {
    None
}

/// CPU time of the whole process from `/proc/self/stat` (user plus system), Linux only.
pub fn process_cpu_time() -> Option<Duration> {
    let text = std::fs::read_to_string("/proc/self/stat").ok()?;
    let fields: Vec<&str> = text.rsplit_once(')')?.1.split_whitespace().collect();
    let user: u64 = fields.get(11)?.parse().ok()?;
    let system: u64 = fields.get(12)?.parse().ok()?;
    // Clock ticks of 1/100 s, the Linux default (sysconf(_SC_CLK_TCK) = 100).
    Some(Duration::from_millis((user + system) * 10))
}

#[cfg(all(target_os = "linux", target_env = "gnu"))]
unsafe extern "C" {
    fn malloc_trim(pad: usize) -> i32;
}

/// Return the allocator's free memory to the operating system (glibc `malloc_trim`); a
/// no-op elsewhere. The kernel's MPFR restarts on near-singular targets allocate and free
/// hundreds of MB per thread, which glibc otherwise keeps in its per-thread arenas.
pub fn release_free_memory() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    // SAFETY: malloc_trim only walks the allocator's own free lists.
    unsafe {
        malloc_trim(0);
    }
}

/// Current resident memory of the process in bytes (`VmRSS`), Linux only.
pub fn resident_bytes() -> Option<u64> {
    let text = std::fs::read_to_string("/proc/self/status").ok()?;
    let line = text.lines().find(|line| line.starts_with("VmRSS:"))?;
    let kilobytes: u64 = line.split_whitespace().nth(1)?.parse().ok()?;
    Some(kilobytes * 1024)
}

/// Peak resident memory of the process in bytes (`VmHWM`), Linux only.
pub fn peak_resident_bytes() -> Option<u64> {
    let text = std::fs::read_to_string("/proc/self/status").ok()?;
    let line = text.lines().find(|line| line.starts_with("VmHWM:"))?;
    let kilobytes: u64 = line.split_whitespace().nth(1)?.parse().ok()?;
    Some(kilobytes * 1024)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn thread_clock_advances_with_work() {
        let watch = Stopwatch::start();
        let mut x = 0.0f64;
        for i in 0..2_000_000 {
            x += (i as f64).sqrt();
        }
        assert!(x > 0.0);
        let time = watch.stop();
        if cfg!(target_os = "linux") {
            let cpu = time.cpu.expect("thread CPU time on Linux");
            assert!(cpu > Duration::ZERO && cpu <= time.wall + Duration::from_millis(5));
            assert!(process_cpu_time().is_some());
            assert!(peak_resident_bytes().unwrap() > 1 << 20);
        }
    }
}
