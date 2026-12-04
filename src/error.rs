//! Library error type.

use std::path::PathBuf;

/// Errors from ingest, FOFN, and TSV write.
#[derive(Debug, thiserror::Error)]
pub enum Error {
    #[error("{path}: {err}")]
    Io {
        path: PathBuf,
        err: std::io::Error,
    },

    #[error("{context}: {err}")]
    IoContext {
        context: String,
        err: std::io::Error,
    },

    #[error("{file}:{line}: {message}")]
    Parse {
        file: String,
        line: usize,
        message: String,
    },

    #[error("{}: no input paths", .0.display())]
    EmptyFofn(PathBuf),

    #[error("{0}")]
    Message(String),
}

impl Error {
    pub(crate) fn io(path: impl Into<PathBuf>, err: std::io::Error) -> Self {
        Self::Io {
            path: path.into(),
            err,
        }
    }

    pub(crate) fn io_context(context: impl Into<String>, err: std::io::Error) -> Self {
        Self::IoContext {
            context: context.into(),
            err,
        }
    }

    pub(crate) fn parse(file: impl Into<String>, line: usize, message: impl Into<String>) -> Self {
        Self::Parse {
            file: file.into(),
            line,
            message: message.into(),
        }
    }

    pub(crate) fn message(msg: impl Into<String>) -> Self {
        Self::Message(msg.into())
    }
}

/// Result alias for library operations.
pub type Result<T> = std::result::Result<T, Error>;
