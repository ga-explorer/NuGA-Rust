//! Error type. Python exceptions map as: ValueError -> Value, RuntimeError -> Runtime,
//! IndexError -> Index, NotImplementedError -> NotImplemented, OverflowError -> Overflow.
use std::cell::RefCell;
use std::fmt;

#[derive(Debug, Clone, PartialEq)]
pub enum NugaError {
    Value(String),
    Runtime(String),
    Index(String),
    NotImplemented(String),
    Overflow(String),
}

impl fmt::Display for NugaError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            NugaError::Value(s) => write!(f, "ValueError: {s}"),
            NugaError::Runtime(s) => write!(f, "RuntimeError: {s}"),
            NugaError::Index(s) => write!(f, "IndexError: {s}"),
            NugaError::NotImplemented(s) => write!(f, "NotImplementedError: {s}"),
            NugaError::Overflow(s) => write!(f, "OverflowError: {s}"),
        }
    }
}

impl std::error::Error for NugaError {}

pub type Result<T> = std::result::Result<T, NugaError>;

pub fn value_err<T>(msg: impl Into<String>) -> Result<T> {
    Err(NugaError::Value(msg.into()))
}
pub fn runtime_err<T>(msg: impl Into<String>) -> Result<T> {
    Err(NugaError::Runtime(msg.into()))
}

thread_local! {
    static WARNINGS: RefCell<Vec<String>> = const { RefCell::new(Vec::new()) };
}

/// Records a `NumericalAccuracyWarning` (Python `warnings.warn`).
pub fn warn(msg: impl Into<String>) {
    WARNINGS.with(|w| w.borrow_mut().push(msg.into()));
}

/// Returns and clears the warnings recorded on this thread.
pub fn take_warnings() -> Vec<String> {
    WARNINGS.with(|w| std::mem::take(&mut *w.borrow_mut()))
}
