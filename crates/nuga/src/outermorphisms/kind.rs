//! The set of properties that [`Outermorphism::classify`](super::Outermorphism::classify) finds.
use std::fmt;
use std::ops::{BitOr, BitOrAssign};

/// The properties of a map. The methods `is_…` of [`Outermorphism`](super::Outermorphism) with the same names explain them.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
pub struct OutermorphismKind(u32);

macro_rules! kinds {
    ($($name:ident = $bit:expr, $text:expr;)*) => {
        impl OutermorphismKind {
            $(pub const $name: Self = Self(1 << $bit);)*
            const NAMES: &'static [(Self, &'static str)] = &[$((Self::$name, $text)),*];
        }
    };
}
kinds! {
    ZERO = 0, "zero"; INJECTIVE = 1, "injective"; SURJECTIVE = 2, "surjective"; INVERTIBLE = 3, "invertible";
    AUTOMORPHISM = 4, "automorphism"; ORIENTATION_PRESERVING = 5, "orientation_preserving"; SIMILARITY = 6, "similarity";
    ISOMETRY = 7, "isometry"; SIMILITUDE = 8, "similitude"; ROTATION = 9, "rotation"; SCALING = 10, "scaling"; IDENTITY = 11, "identity";
    PROJECTION = 12, "projection"; ORTHOGONAL_PROJECTION = 13, "orthogonal_projection"; INVOLUTION = 14, "involution";
    SELF_ADJOINT = 15, "self_adjoint"; SKEW_ADJOINT = 16, "skew_adjoint"; NORMAL = 17, "normal";
}
impl OutermorphismKind {
    pub const NONE: Self = Self(0);

    /// True if all properties of `other` are present.
    pub fn contains(self, other: Self) -> bool {
        self.0 & other.0 == other.0
    }
    /// One bit for each property, in the order of the constants.
    pub fn bits(self) -> u32 {
        self.0
    }
    /// The names of the properties.
    pub fn names(self) -> Vec<&'static str> {
        Self::NAMES.iter().filter(|(kind, _)| self.contains(*kind)).map(|(_, name)| *name).collect()
    }
}
impl BitOr for OutermorphismKind {
    type Output = Self;
    fn bitor(self, other: Self) -> Self {
        Self(self.0 | other.0)
    }
}
impl BitOrAssign for OutermorphismKind {
    fn bitor_assign(&mut self, other: Self) {
        self.0 |= other.0;
    }
}
impl fmt::Display for OutermorphismKind {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.names().join(", "))
    }
}
