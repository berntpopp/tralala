//! Output files: refused when they would overwrite an input or each other, checked before the
//! work starts, and put in place whole (a temporary file beside the target, then a rename). A
//! target that a rename would detach from its other hard links or its owner is written in place.

use std::fs::{self, File, OpenOptions};
use std::io::{self, BufWriter, Write};
use std::os::unix::ffi::OsStrExt as _;
use std::os::unix::fs::{MetadataExt as _, fchown};
use std::path::{Path, PathBuf};

const OUT_BUF_BYTES: usize = 64 * 1024;
/// Symbolic links followed before a path counts as unresolvable (Linux itself stops at 40).
const MAX_LINKS: usize = 40;

/// A path given on the command line and the option that named it.
pub(crate) type Named<'a> = (&'a str, &'a Path);

/// Where an output goes.
#[derive(Debug)]
enum Sink {
    Stdout,
    /// Opened only when written: a device or pipe, or a file that a new one cannot stand in for:
    /// one with several hard links, of another owner, or in a directory that takes no new file.
    Direct(PathBuf),
    /// Written to `temp` (once opened), renamed onto `dest` by [`Output::commit`].
    Renamed {
        dest: PathBuf,
        temp: Option<PathBuf>,
    },
}

/// One output of a command. Dropped without [`Self::commit`], it leaves no temporary file and
/// the target as it was.
#[derive(Debug)]
pub(crate) struct Output {
    what: &'static str,
    given: PathBuf,
    sink: Sink,
}

impl Output {
    /// The output `path` (`None`: stdout) of a `what`, after checking that it can be written.
    pub(crate) fn prepare(what: &'static str, path: Option<&Path>) -> Result<Self, String> {
        let given = path.map_or_else(PathBuf::new, Path::to_path_buf);
        let sink = path.map_or(Ok(Sink::Stdout), |p| {
            sink_for(p).map_err(|e| create_error(what, p, &e))
        })?;
        Ok(Self { what, given, sink })
    }

    /// The path given for it (`None`: stdout).
    pub(crate) fn path(&self) -> Option<&Path> {
        (!matches!(self.sink, Sink::Stdout)).then_some(self.given.as_path())
    }

    /// Opens the output for writing; `stdout_sink` serves the stdout one.
    pub(crate) fn open<'a, W: Write>(
        &mut self,
        stdout_sink: &'a mut W,
    ) -> Result<BufWriter<Box<dyn Write + 'a>>, String> {
        let file = match &mut self.sink {
            Sink::Stdout => {
                return Ok(BufWriter::with_capacity(
                    OUT_BUF_BYTES,
                    Box::new(stdout_sink),
                ));
            }
            Sink::Direct(p) => File::create(p),
            Sink::Renamed { dest, temp } => create_temp(dest).map(|(path, file)| {
                *temp = Some(path);
                file
            }),
        };
        let file = file.map_err(|e| create_error(self.what, &self.given, &e))?;
        Ok(BufWriter::with_capacity(OUT_BUF_BYTES, Box::new(file)))
    }

    /// Puts the finished file in place.
    pub(crate) fn commit(mut self) -> Result<(), String> {
        let Sink::Renamed { dest, temp } = &mut self.sink else {
            return Ok(());
        };
        let Some(path) = temp.as_deref() else {
            return Ok(());
        };
        // A file mounted on its own (a container's bind mount) cannot be replaced, only written.
        let placed = fs::rename(path, dest.as_path())
            .or_else(|_| fs::copy(path, dest.as_path()).and_then(|_| fs::remove_file(path)));
        placed.map_err(|e| create_error(self.what, &self.given, &e))?;
        *temp = None;
        Ok(())
    }
}

impl Drop for Output {
    fn drop(&mut self) {
        if let Sink::Renamed { temp: Some(p), .. } = &self.sink {
            let _ = fs::remove_file(p);
        }
    }
}

fn create_error(what: &str, path: &Path, e: &io::Error) -> String {
    format!("failed creating {what} '{}': {e}", path.display())
}

/// Writes one output whole: opens it, runs `write`, flushes and commits.
pub(crate) fn write_single<W: Write>(
    mut out: Output,
    stdout_sink: &mut W,
    write: impl FnOnce(&mut dyn Write) -> Result<(), String>,
) -> Result<(), String> {
    let mut bw = out.open(stdout_sink)?;
    write(&mut bw)?;
    bw.flush().map_err(|e| e.to_string())?;
    drop(bw);
    out.commit()
}

/// Chooses how `path` is written and checks that it can be, leaving it untouched.
fn sink_for(path: &Path) -> io::Result<Sink> {
    let direct = || Sink::Direct(path.to_path_buf());
    let Some(dest) = resolve(path)? else {
        return Ok(direct());
    };
    match fs::metadata(&dest) {
        Ok(m) if m.is_dir() => return Err(io::Error::from(io::ErrorKind::IsADirectory)),
        // Opened at the write: opening a pipe here could wait for its reader for ever.
        Ok(m) if !m.is_file() => return Ok(direct()),
        // A read-only file stays an error, though a rename could replace it.
        Ok(m) => {
            drop(OpenOptions::new().write(true).open(&dest)?);
            if m.nlink() > 1 {
                return Ok(direct());
            }
        }
        Err(e) if e.kind() == io::ErrorKind::NotFound => {}
        Err(e) => return Err(e),
    }
    match create_temp(&dest) {
        Ok((temp, file)) => {
            drop(file);
            fs::remove_file(temp)?;
            Ok(Sink::Renamed { dest, temp: None })
        }
        // An existing writable file beside which no file like it can be made.
        Err(_) if dest.is_file() => Ok(direct()),
        Err(e) => Err(e),
    }
}

/// Gives the new `file` the owner, group and permissions of the target it will replace.
fn like_target(file: &File, target: &fs::Metadata) -> io::Result<()> {
    let own = file.metadata()?;
    if (own.uid(), own.gid()) != (target.uid(), target.gid()) {
        fchown(file, Some(target.uid()), Some(target.gid()))?;
    }
    // Best effort: a file system without permissions keeps its default.
    let _ = file.set_permissions(target.permissions());
    Ok(())
}

/// A new hidden file beside `dest`, [like](like_target) the file it will replace.
fn create_temp(dest: &Path) -> io::Result<(PathBuf, File)> {
    let name = dest.file_name().unwrap_or_default().to_string_lossy();
    // Cut so that a long target name still leaves a valid one (255 bytes on common systems).
    let name: String = name.chars().take(40).collect();
    let mut last = io::Error::from(io::ErrorKind::AlreadyExists);
    for n in 0..100_u32 {
        let temp = dest.with_file_name(format!(".{name}.{}-{n}.tmp", std::process::id()));
        match OpenOptions::new().write(true).create_new(true).open(&temp) {
            Ok(file) => {
                if let Ok(m) = fs::metadata(dest)
                    && let Err(e) = like_target(&file, &m)
                {
                    let _ = fs::remove_file(&temp);
                    return Err(e);
                }
                return Ok((temp, file));
            }
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists => last = e,
            Err(e) => return Err(e),
        }
    }
    Err(last)
}

/// The file `path` names after following symbolic links, whether or not it exists yet; `None`
/// for a device or descriptor path (`/dev/stdout`, `/dev/fd/63`), which must be opened as given.
fn resolve(path: &Path) -> io::Result<Option<PathBuf>> {
    let mut p = path.to_path_buf();
    for _ in 0..MAX_LINKS {
        // `file_name` would drop the end that says "directory".
        let text = p.as_os_str().as_bytes();
        if text.ends_with(b"/") || text.ends_with(b"/.") {
            return Err(io::Error::from(io::ErrorKind::IsADirectory));
        }
        p = std::path::absolute(&p)?;
        let device = p.starts_with("/dev") && !p.starts_with("/dev/shm");
        if device || p.starts_with("/proc") {
            return Ok(None);
        }
        let Some((dir, name)) = p.parent().zip(p.file_name()) else {
            return Err(io::Error::from(io::ErrorKind::IsADirectory));
        };
        let dir = dir.canonicalize()?;
        match fs::read_link(dir.join(name)) {
            Ok(link) => p = dir.join(link),
            Err(_) => return Ok(Some(dir.join(name))),
        }
    }
    Err(io::Error::other("too many levels of symbolic links"))
}

/// Whether two paths name the same file: the same name after links, or (hard links, bind mounts)
/// the same file on disk. Devices, pipes and unresolvable paths are never the same.
fn same_file(a: &Path, b: &Path) -> bool {
    let (Ok(Some(ra)), Ok(Some(rb))) = (resolve(a), resolve(b)) else {
        return false;
    };
    match (fs::metadata(&ra), fs::metadata(&rb)) {
        (Ok(x), Ok(y)) => x.is_file() && x.dev() == y.dev() && x.ino() == y.ino(),
        (Err(_), Err(_)) => ra == rb,
        _ => false,
    }
}

/// Whether output `out` would overwrite `input`, for a pack directory any pack in it.
fn overwrites(out: &Path, input: &Path) -> bool {
    if input.is_dir() {
        let packs = crate::catalog::pack_files(input).unwrap_or_default();
        return packs.iter().any(|p| same_file(out, p));
    }
    same_file(out, input)
}

/// Rejects an output that is one of the inputs or another output.
pub(crate) fn check_distinct(inputs: &[Named<'_>], outputs: &[Named<'_>]) -> Result<(), String> {
    for (i, &(flag, path)) in outputs.iter().enumerate() {
        let clash = |o: &&Named<'_>| same_file(path, o.1);
        if let Some((other, _)) = inputs.iter().find(|i| overwrites(path, i.1)) {
            return Err(format!(
                "{flag} '{}' is also the {other} input: it would be overwritten",
                path.display()
            ));
        }
        if let Some((other, _)) = outputs[..i].iter().find(clash) {
            return Err(format!(
                "{flag} and {other} both write '{}': give each its own file",
                path.display()
            ));
        }
    }
    Ok(())
}

/// The one output `-o` of a subcommand, checked against its `inputs` (named by `flags`).
pub(crate) fn prepare_single(
    (flags, inputs): (&str, &[Option<&PathBuf>]),
    path: Option<&Path>,
    what: &'static str,
) -> Result<Output, String> {
    let named: Vec<Named<'_>> = (inputs.iter().flatten())
        .map(|p| (flags, p.as_path()))
        .collect();
    check_distinct(
        &named,
        &path.map(|p| ("--out", p)).into_iter().collect::<Vec<_>>(),
    )?;
    Output::prepare(what, path)
}

#[cfg(test)]
#[path = "output_tests.rs"]
mod tests;
