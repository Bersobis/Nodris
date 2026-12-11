//! Model points and the coordinate entry a user types.

use std::fmt;

/// A joint position in metres, in the model's world axes.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Point {
    /// Position along the global X axis.
    pub x: f64,
    /// Position along the global Y axis.
    pub y: f64,
    /// Position along the global Z axis.
    pub z: f64,
}

impl Point {
    /// The model origin.
    pub const ORIGIN: Point = Point {
        x: 0.0,
        y: 0.0,
        z: 0.0,
    };

    /// A point from its three coordinates.
    pub fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    /// This point moved by `offset`.
    pub fn plus(self, offset: Point) -> Self {
        Self::new(self.x + offset.x, self.y + offset.y, self.z + offset.z)
    }

    /// True when both points name the same position.
    ///
    /// The tolerance is for typed coordinates only, so a repeat of the same
    /// text compares equal while two genuinely different picks do not.
    pub fn same_as(self, other: Point) -> bool {
        const EPSILON: f64 = 1e-9;
        (self.x - other.x).abs() < EPSILON
            && (self.y - other.y).abs() < EPSILON
            && (self.z - other.z).abs() < EPSILON
    }
}

/// Why a typed coordinate could not be read.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PointError {
    /// The line held no coordinate.
    Empty,
    /// The line did not have two or three comma-separated values.
    WrongCount,
    /// One value was not a number.
    NotANumber,
    /// One value was infinite or not a number.
    NotFinite,
}

impl fmt::Display for PointError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            PointError::Empty => formatter.write_str("Enter a point as x,y,z or @dx,dy,dz."),
            PointError::WrongCount => {
                formatter.write_str("A point needs two or three values, for example 1,2,0.")
            }
            PointError::NotANumber => formatter.write_str("Every coordinate must be a number."),
            PointError::NotFinite => formatter.write_str("Every coordinate must be finite."),
        }
    }
}

/// Read a typed coordinate.
///
/// `x,y` and `x,y,z` are absolute positions; a leading `@` makes the values an
/// offset from `base`. A missing Z value is zero.
pub fn parse(text: &str, base: Point) -> Result<Point, PointError> {
    let text = text.trim();
    if text.is_empty() {
        return Err(PointError::Empty);
    }
    let (text, relative) = match text.strip_prefix('@') {
        Some(rest) => (rest, true),
        None => (text, false),
    };

    let parts: Vec<&str> = text.split(',').map(str::trim).collect();
    if parts.len() != 2 && parts.len() != 3 {
        return Err(PointError::WrongCount);
    }

    let mut values = [0.0; 3];
    for (slot, part) in values.iter_mut().zip(&parts) {
        let value: f64 = part.parse().map_err(|_| PointError::NotANumber)?;
        if !value.is_finite() {
            return Err(PointError::NotFinite);
        }
        *slot = value;
    }

    let point = Point::new(values[0], values[1], values[2]);
    Ok(if relative { base.plus(point) } else { point })
}
