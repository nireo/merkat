//! How much memory there is to count in.

/// Assumed where the system does not say.
const FALLBACK: u64 = 4 << 30;

/// The bytes of memory this process may use: the machine's, or the limit of
/// its control group (a batch system's or container's) if that is lower.
pub fn total_memory() -> u64 {
    let physical = physical_memory().unwrap_or(FALLBACK);
    group_limit().map_or(physical, |limit| limit.min(physical))
}

#[cfg(unix)]
fn physical_memory() -> Option<u64> {
    // SAFETY: sysconf has no preconditions.
    let (pages, size) = unsafe {
        (
            libc::sysconf(libc::_SC_PHYS_PAGES),
            libc::sysconf(libc::_SC_PAGESIZE),
        )
    };
    let bytes = u64::try_from(pages)
        .ok()?
        .checked_mul(u64::try_from(size).ok()?)?;
    (bytes > 0).then_some(bytes)
}

#[cfg(not(unix))]
fn physical_memory() -> Option<u64> {
    None
}

#[cfg(target_os = "linux")]
fn group_limit() -> Option<u64> {
    let groups = std::fs::read_to_string("/proc/self/cgroup").ok()?;
    let read = |path: String| {
        let limit = std::fs::read_to_string(path).ok()?;
        // No limit is "max", or (in version 1) a number beyond any memory.
        limit.trim().parse::<u64>().ok()
    };
    groups
        .lines()
        .filter_map(|line| limit_of(line, &read))
        .min()
}

#[cfg(not(target_os = "linux"))]
fn group_limit() -> Option<u64> {
    None
}

/// The lowest memory limit of the control group that a line of
/// `/proc/self/cgroup` names, and those it is in. `read` gets the number in a
/// file, if it has one.
#[cfg(any(test, target_os = "linux"))]
fn limit_of(line: &str, read: &impl Fn(String) -> Option<u64>) -> Option<u64> {
    let mut fields = line.splitn(3, ':');
    let (_, controllers, path) = (fields.next()?, fields.next()?, fields.next()?);
    let (root, file) = if controllers.is_empty() {
        ("/sys/fs/cgroup", "memory.max")
    } else if controllers.split(',').any(|name| name == "memory") {
        ("/sys/fs/cgroup/memory", "memory.limit_in_bytes")
    } else {
        return None;
    };
    let mut path = path.trim_end_matches('/');
    let mut lowest = None;
    loop {
        if let Some(limit) = read(format!("{root}{path}/{file}")) {
            lowest = Some(lowest.map_or(limit, |lowest: u64| lowest.min(limit)));
        }
        match path.rfind('/') {
            Some(parent) => path = &path[..parent],
            None => return lowest,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn there_is_some_memory() {
        assert!(total_memory() >= 64 << 20);
    }

    #[test]
    fn the_lowest_limit_of_nested_groups_counts() {
        let files = |path: String| match path.as_str() {
            "/sys/fs/cgroup/slurm/job_1/memory.max" => Some(16 << 30),
            "/sys/fs/cgroup/slurm/memory.max" => Some(64 << 30),
            "/sys/fs/cgroup/memory/slurm/job_1/memory.limit_in_bytes" => Some(8 << 30),
            _ => None,
        };
        assert_eq!(limit_of("0::/slurm/job_1/step_0", &files), Some(16 << 30));
        assert_eq!(limit_of("0::/slurm", &files), Some(64 << 30));
        assert_eq!(limit_of("0::/", &files), None);
        assert_eq!(limit_of("4:memory:/slurm/job_1/step_0", &files), Some(8 << 30));
        assert_eq!(limit_of("3:cpu,cpuacct:/slurm/job_1", &files), None);
        assert_eq!(limit_of("nonsense", &files), None);
    }
}
