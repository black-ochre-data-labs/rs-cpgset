//! Plain and gzip input/output helpers.

use std::fs::File;
use std::io::{self, BufWriter, Read, Write};
use std::path::Path;

use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;

use crate::error::{Error, Result};

fn ends_with_gz(path: &Path) -> bool {
    path.as_os_str()
        .to_str()
        .map(|s| s.ends_with(".gz"))
        .unwrap_or_else(|| {
            path.as_os_str()
                .as_encoded_bytes()
                .ends_with(b".gz")
        })
}

/// Plain or multi-member gzip input (`.gz` uses `MultiGzDecoder`, matching Go).
pub enum Input {
    Plain(File),
    Gzip(MultiGzDecoder<File>),
}

impl Read for Input {
    #[inline]
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self {
            Input::Plain(f) => f.read(buf),
            Input::Gzip(g) => g.read(buf),
        }
    }
}

/// Opens a plain or gzip-compressed file (`.gz` suffix) for reading.
pub fn open_input(path: &Path) -> Result<Input> {
    let file = File::open(path).map_err(|e| Error::io(path, e))?;
    if ends_with_gz(path) {
        Ok(Input::Gzip(MultiGzDecoder::new(file)))
    } else {
        Ok(Input::Plain(file))
    }
}

enum RawOutput {
    Plain(File),
    Gzip(GzEncoder<BufWriter<File>>),
}

/// Plain or gzip output. Call [`Output::finish`] (or drop) to write the gzip trailer.
pub struct Output {
    inner: Option<RawOutput>,
}

impl Output {
    /// Flush and finish the gzip trailer if applicable.
    pub fn finish(mut self) -> io::Result<()> {
        self.finish_inner()
    }

    fn finish_inner(&mut self) -> io::Result<()> {
        match self.inner.take() {
            Some(RawOutput::Gzip(enc)) => {
                // finish() writes the gzip trailer and returns the BufWriter;
                // flush that so compressed bytes reach disk.
                let mut buf = enc.finish()?;
                buf.flush()
            }
            Some(RawOutput::Plain(mut f)) => f.flush(),
            None => Ok(()),
        }
    }
}

impl Drop for Output {
    fn drop(&mut self) {
        let _ = self.finish_inner();
    }
}

impl Write for Output {
    #[inline]
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        match self.inner.as_mut() {
            Some(RawOutput::Plain(f)) => f.write(buf),
            Some(RawOutput::Gzip(g)) => g.write(buf),
            None => Err(io::Error::new(
                io::ErrorKind::BrokenPipe,
                "output already closed",
            )),
        }
    }

    #[inline]
    fn flush(&mut self) -> io::Result<()> {
        match self.inner.as_mut() {
            Some(RawOutput::Plain(f)) => f.flush(),
            Some(RawOutput::Gzip(g)) => g.flush(),
            None => Ok(()),
        }
    }
}

/// Creates a plain or gzip-compressed file (`.gz` suffix) for writing.
///
/// Gzip uses `Compression::fast()` (flate2 level 1) with a 128 KiB `BufWriter`
/// under the encoder so deflate sees large chunks. Decompressed TSV content is
/// unchanged; only the compressed bitstream may differ from level 6.
pub fn open_output(path: &Path) -> Result<Output> {
    let file = File::create(path).map_err(|e| Error::io(path, e))?;
    let raw = if ends_with_gz(path) {
        RawOutput::Gzip(GzEncoder::new(
            BufWriter::with_capacity(128 * 1024, file),
            Compression::fast(),
        ))
    } else {
        RawOutput::Plain(file)
    };
    Ok(Output { inner: Some(raw) })
}
