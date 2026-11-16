//! Named phase boundaries for an optional host-installed timer (the CLI's `TRL_TIMING`).

use std::sync::OnceLock;

static HOOK: OnceLock<fn(&'static str)> = OnceLock::new();

/// Installs `hook`, called with each phase name as that phase ends; the first install wins.
pub fn set_hook(hook: fn(&'static str)) {
    let _ = HOOK.set(hook);
}

/// Marks the end of phase `name`: a no-op unless a hook is installed.
#[inline]
pub fn mark(name: &'static str) {
    if let Some(hook) = HOOK.get() {
        hook(name);
    }
}

static DBG_HOOK: OnceLock<fn(&str)> = OnceLock::new();

/// Installs `hook` for diagnostic lines (the CLI's `TRL_DBG`); the first install wins.
pub fn set_dbg_hook(hook: fn(&str)) {
    let _ = DBG_HOOK.set(hook);
}

/// Whether a diagnostic hook is installed (callers skip work whose only output is a `dbg` line).
pub(crate) fn dbg_enabled() -> bool {
    DBG_HOOK.get().is_some()
}

/// Sends the line built by `line` to the diagnostic hook: a no-op (never built) unless installed.
pub(crate) fn dbg(line: impl FnOnce() -> String) {
    if let Some(hook) = DBG_HOOK.get() {
        hook(&line());
    }
}
