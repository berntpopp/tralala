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
