//! A small JSON tree with canonical output.
//!
//! The document format is JSON because a model should be diffable in git. That
//! only works if the same tree always produces the same bytes: keys in one
//! order, numbers spelled one way, no trailing spaces. `serde_json` is a fine
//! parser but its key order follows insertion, and a diff that reorders keys is
//! a diff that hides a real change.
//!
//! So this module owns the tree, the writer and the parser. Objects are a
//! `BTreeMap`, which sorts keys by construction rather than by convention, and
//! numbers are formatted with Rust's shortest round-trip spelling after two
//! normalisations: `-0` becomes `0`, and an integral value is written without a
//! fractional part.
//!
//! Errors carry a line and a column, because "invalid JSON" tells a reader
//! nothing they did not already know.

use std::collections::BTreeMap;
use std::fmt;

use nodris_core::math::Real;

/// A JSON value.
#[derive(Clone, Debug, PartialEq)]
pub enum Json {
    /// `null`.
    Null,
    /// `true` or `false`.
    Bool(bool),
    /// A number. JSON has one number type; this one is a double.
    Number(Real),
    /// A string.
    String(String),
    /// An array.
    Array(Vec<Json>),
    /// An object, with its keys in sorted order.
    Object(BTreeMap<String, Json>),
}

impl Json {
    /// An empty object.
    pub fn object() -> Self {
        Self::Object(BTreeMap::new())
    }

    /// An empty array.
    pub fn array() -> Self {
        Self::Array(Vec::new())
    }

    /// A string value.
    pub fn string(value: impl Into<String>) -> Self {
        Self::String(value.into())
    }

    /// A number value.
    pub fn number(value: Real) -> Self {
        Self::Number(value)
    }

    /// Inserts into an object, replacing a key that is already there.
    ///
    /// Returns the value unchanged when this is not an object, so a caller
    /// building a tree cannot panic on a shape it did not expect.
    pub fn insert(&mut self, key: impl Into<String>, value: Json) -> &mut Self {
        if let Self::Object(map) = self {
            map.insert(key.into(), value);
        }
        self
    }

    /// The value under a key, when this is an object.
    pub fn get(&self, key: &str) -> Option<&Json> {
        match self {
            Self::Object(map) => map.get(key),
            _ => None,
        }
    }

    /// The string, when this is one.
    pub fn as_str(&self) -> Option<&str> {
        match self {
            Self::String(value) => Some(value),
            _ => None,
        }
    }

    /// The number, when this is one.
    pub fn as_number(&self) -> Option<Real> {
        match self {
            Self::Number(value) => Some(*value),
            _ => None,
        }
    }

    /// The boolean, when this is one.
    pub fn as_bool(&self) -> Option<bool> {
        match self {
            Self::Bool(value) => Some(*value),
            _ => None,
        }
    }

    /// The array, when this is one.
    pub fn as_array(&self) -> Option<&[Json]> {
        match self {
            Self::Array(values) => Some(values),
            _ => None,
        }
    }

    /// The object, when this is one.
    pub fn as_object(&self) -> Option<&BTreeMap<String, Json>> {
        match self {
            Self::Object(map) => Some(map),
            _ => None,
        }
    }

    /// Canonical text: sorted keys, two-space indentation, a trailing newline.
    pub fn write(&self) -> String {
        let mut out = String::new();
        self.write_into(&mut out, 0);
        out.push('\n');
        out
    }

    /// Canonical text on one line, for a fingerprint or a log.
    pub fn write_compact(&self) -> String {
        let mut out = String::new();
        self.write_compact_into(&mut out);
        out
    }

    fn write_into(&self, out: &mut String, depth: usize) {
        match self {
            Self::Object(map) if map.is_empty() => out.push_str("{}"),
            Self::Array(values) if values.is_empty() => out.push_str("[]"),
            Self::Object(map) => {
                out.push_str("{\n");
                for (position, (key, value)) in map.iter().enumerate() {
                    indent(out, depth + 1);
                    write_string(out, key);
                    out.push_str(": ");
                    value.write_into(out, depth + 1);
                    if position + 1 < map.len() {
                        out.push(',');
                    }
                    out.push('\n');
                }
                indent(out, depth);
                out.push('}');
            }
            Self::Array(values) => {
                out.push_str("[\n");
                for (position, value) in values.iter().enumerate() {
                    indent(out, depth + 1);
                    value.write_into(out, depth + 1);
                    if position + 1 < values.len() {
                        out.push(',');
                    }
                    out.push('\n');
                }
                indent(out, depth);
                out.push(']');
            }
            Self::Null => out.push_str("null"),
            Self::Bool(true) => out.push_str("true"),
            Self::Bool(false) => out.push_str("false"),
            Self::Number(value) => out.push_str(&write_number(*value)),
            Self::String(value) => write_string(out, value),
        }
    }

    fn write_compact_into(&self, out: &mut String) {
        match self {
            Self::Object(map) => {
                out.push('{');
                for (position, (key, value)) in map.iter().enumerate() {
                    if position > 0 {
                        out.push(',');
                    }
                    write_string(out, key);
                    out.push(':');
                    value.write_compact_into(out);
                }
                out.push('}');
            }
            Self::Array(values) => {
                out.push('[');
                for (position, value) in values.iter().enumerate() {
                    if position > 0 {
                        out.push(',');
                    }
                    value.write_compact_into(out);
                }
                out.push(']');
            }
            Self::Null => out.push_str("null"),
            Self::Bool(true) => out.push_str("true"),
            Self::Bool(false) => out.push_str("false"),
            Self::Number(value) => out.push_str(&write_number(*value)),
            Self::String(value) => write_string(out, value),
        }
    }
}

fn indent(out: &mut String, depth: usize) {
    for _ in 0..depth {
        out.push_str("  ");
    }
}

/// The one spelling of a number this format allows.
///
/// `-0` is written `0`, an integral value without a fractional part, and
/// everything else with Rust's shortest round-trip form.
fn write_number(value: Real) -> String {
    if !value.is_finite() {
        // JSON has no spelling for these. Writing `null` would silently turn a
        // bug into missing data, so the number is written as the string it is.
        return format!("{:?}", value);
    }
    if value == 0.0 {
        return "0".to_string();
    }
    if value.fract() == 0.0 && value.abs() < 1.0e15 {
        return format!("{}", value as i64);
    }
    format!("{value}")
}

fn write_string(out: &mut String, value: &str) {
    out.push('"');
    for character in value.chars() {
        match character {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            '\u{08}' => out.push_str("\\b"),
            '\u{0c}' => out.push_str("\\f"),
            character if (character as u32) < 0x20 => {
                out.push_str(&format!("\\u{:04x}", character as u32));
            }
            character => out.push(character),
        }
    }
    out.push('"');
}

/// Why a document could not be parsed.
#[derive(Clone, Debug, PartialEq)]
pub struct ParseError {
    /// Line number, counting from one.
    pub line: usize,
    /// Column number, counting from one.
    pub column: usize,
    /// What went wrong, in words.
    pub message: String,
}

impl fmt::Display for ParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "line {}, column {}: {}",
            self.line, self.column, self.message
        )
    }
}

impl std::error::Error for ParseError {}

/// Parses a JSON document.
pub fn parse(text: &str) -> Result<Json, ParseError> {
    let mut parser = Parser {
        bytes: text.as_bytes(),
        position: 0,
        line: 1,
        column: 1,
    };
    parser.skip_whitespace();
    let value = parser.value()?;
    parser.skip_whitespace();
    if parser.position < parser.bytes.len() {
        return Err(parser.error("trailing characters after the document"));
    }
    Ok(value)
}

struct Parser<'a> {
    bytes: &'a [u8],
    position: usize,
    line: usize,
    column: usize,
}

impl Parser<'_> {
    fn error(&self, message: impl Into<String>) -> ParseError {
        ParseError {
            line: self.line,
            column: self.column,
            message: message.into(),
        }
    }

    fn peek(&self) -> Option<u8> {
        self.bytes.get(self.position).copied()
    }

    fn bump(&mut self) -> Option<u8> {
        let byte = self.peek()?;
        self.position += 1;
        if byte == b'\n' {
            self.line += 1;
            self.column = 1;
        } else {
            self.column += 1;
        }
        Some(byte)
    }

    fn skip_whitespace(&mut self) {
        while let Some(byte) = self.peek() {
            if matches!(byte, b' ' | b'\t' | b'\n' | b'\r') {
                self.bump();
            } else {
                break;
            }
        }
    }

    fn expect(&mut self, byte: u8) -> Result<(), ParseError> {
        match self.bump() {
            Some(found) if found == byte => Ok(()),
            Some(found) => Err(self.error(format!(
                "expected `{}`, found `{}`",
                byte as char, found as char
            ))),
            None => Err(self.error(format!("expected `{}`, found end of input", byte as char))),
        }
    }

    fn value(&mut self) -> Result<Json, ParseError> {
        match self.peek() {
            Some(b'{') => self.object(),
            Some(b'[') => self.array(),
            Some(b'"') => Ok(Json::String(self.string()?)),
            Some(b't') => self.literal("true", Json::Bool(true)),
            Some(b'f') => self.literal("false", Json::Bool(false)),
            Some(b'n') => self.literal("null", Json::Null),
            Some(byte) if byte == b'-' || byte.is_ascii_digit() => self.number(),
            Some(byte) => Err(self.error(format!("unexpected `{}`", byte as char))),
            None => Err(self.error("unexpected end of input")),
        }
    }

    fn literal(&mut self, word: &str, value: Json) -> Result<Json, ParseError> {
        for expected in word.bytes() {
            match self.bump() {
                Some(found) if found == expected => {}
                _ => return Err(self.error(format!("expected `{word}`"))),
            }
        }
        Ok(value)
    }

    fn object(&mut self) -> Result<Json, ParseError> {
        self.expect(b'{')?;
        let mut map = BTreeMap::new();
        self.skip_whitespace();
        if self.peek() == Some(b'}') {
            self.bump();
            return Ok(Json::Object(map));
        }
        loop {
            self.skip_whitespace();
            let key = self.string()?;
            self.skip_whitespace();
            self.expect(b':')?;
            self.skip_whitespace();
            let value = self.value()?;
            if map.insert(key.clone(), value).is_some() {
                return Err(self.error(format!("duplicate key `{key}`")));
            }
            self.skip_whitespace();
            match self.bump() {
                Some(b',') => continue,
                Some(b'}') => return Ok(Json::Object(map)),
                _ => return Err(self.error("expected `,` or `}` in an object")),
            }
        }
    }

    fn array(&mut self) -> Result<Json, ParseError> {
        self.expect(b'[')?;
        let mut values = Vec::new();
        self.skip_whitespace();
        if self.peek() == Some(b']') {
            self.bump();
            return Ok(Json::Array(values));
        }
        loop {
            self.skip_whitespace();
            values.push(self.value()?);
            self.skip_whitespace();
            match self.bump() {
                Some(b',') => continue,
                Some(b']') => return Ok(Json::Array(values)),
                _ => return Err(self.error("expected `,` or `]` in an array")),
            }
        }
    }

    fn string(&mut self) -> Result<String, ParseError> {
        self.expect(b'"')?;
        let mut out = String::new();
        loop {
            match self.bump() {
                None => return Err(self.error("unterminated string")),
                Some(b'"') => return Ok(out),
                Some(b'\\') => {
                    let escape = self
                        .bump()
                        .ok_or_else(|| self.error("unterminated escape"))?;
                    match escape {
                        b'"' => out.push('"'),
                        b'\\' => out.push('\\'),
                        b'/' => out.push('/'),
                        b'b' => out.push('\u{08}'),
                        b'f' => out.push('\u{0c}'),
                        b'n' => out.push('\n'),
                        b'r' => out.push('\r'),
                        b't' => out.push('\t'),
                        b'u' => {
                            let mut code = 0_u32;
                            for _ in 0..4 {
                                let digit = self
                                    .bump()
                                    .ok_or_else(|| self.error("truncated unicode escape"))?;
                                code = code * 16
                                    + match digit {
                                        b'0'..=b'9' => u32::from(digit - b'0'),
                                        b'a'..=b'f' => u32::from(digit - b'a') + 10,
                                        b'A'..=b'F' => u32::from(digit - b'A') + 10,
                                        _ => return Err(self.error("bad hex digit in an escape")),
                                    };
                            }
                            let character = char::from_u32(code)
                                .ok_or_else(|| self.error("not a scalar value"))?;
                            out.push(character);
                        }
                        other => {
                            return Err(self.error(format!("unknown escape `\\{}`", other as char)))
                        }
                    }
                }
                Some(byte) if byte < 0x20 => {
                    return Err(self.error("a raw control character in a string"))
                }
                Some(byte) => {
                    // Collect the whole UTF-8 sequence the first byte announced.
                    let width = utf8_width(byte);
                    let start = self.position - 1;
                    for _ in 1..width {
                        self.bump();
                    }
                    let slice = &self.bytes[start..self.position];
                    match std::str::from_utf8(slice) {
                        Ok(text) => out.push_str(text),
                        Err(_) => return Err(self.error("invalid UTF-8 in a string")),
                    }
                }
            }
        }
    }

    fn number(&mut self) -> Result<Json, ParseError> {
        let start = self.position;
        if self.peek() == Some(b'-') {
            self.bump();
        }
        while matches!(self.peek(), Some(byte) if byte.is_ascii_digit()) {
            self.bump();
        }
        if self.peek() == Some(b'.') {
            self.bump();
            while matches!(self.peek(), Some(byte) if byte.is_ascii_digit()) {
                self.bump();
            }
        }
        if matches!(self.peek(), Some(b'e' | b'E')) {
            self.bump();
            if matches!(self.peek(), Some(b'+' | b'-')) {
                self.bump();
            }
            while matches!(self.peek(), Some(byte) if byte.is_ascii_digit()) {
                self.bump();
            }
        }
        let text = std::str::from_utf8(&self.bytes[start..self.position])
            .map_err(|_| self.error("invalid UTF-8 in a number"))?;
        text.parse::<Real>()
            .map(Json::Number)
            .map_err(|_| self.error(format!("`{text}` is not a number")))
    }
}

fn utf8_width(first: u8) -> usize {
    match first {
        0x00..=0x7f => 1,
        0xc0..=0xdf => 2,
        0xe0..=0xef => 3,
        _ => 4,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample() -> Json {
        let mut root = Json::object();
        root.insert("b", Json::number(2.0));
        root.insert("a", Json::String("first".to_string()));
        let mut nested = Json::object();
        nested.insert("z", Json::Bool(true));
        nested.insert("y", Json::array());
        root.insert("c", nested);
        root
    }

    #[test]
    fn keys_come_out_sorted_whatever_the_insertion_order() {
        let text = sample().write();
        let a = text.find("\"a\"").expect("a key");
        let b = text.find("\"b\"").expect("b key");
        let c = text.find("\"c\"").expect("c key");
        assert!(a < b && b < c, "{text}");
    }

    #[test]
    fn two_trees_with_the_same_content_write_the_same_bytes() {
        let mut first = Json::object();
        first.insert("x", Json::number(1.0));
        first.insert("y", Json::number(2.0));

        let mut second = Json::object();
        second.insert("y", Json::number(2.0));
        second.insert("x", Json::number(1.0));

        assert_eq!(first.write(), second.write());
        assert_eq!(first.write_compact(), second.write_compact());
    }

    #[test]
    fn a_document_round_trips_through_text() {
        let original = sample();
        let text = original.write();
        let parsed = parse(&text).expect("canonical text parses");
        assert_eq!(parsed, original);
        // And writing it again is the same bytes, so the format is a fixed
        // point.
        assert_eq!(parsed.write(), text);
    }

    #[test]
    fn numbers_have_one_spelling() {
        assert_eq!(write_number(1.0), "1");
        assert_eq!(write_number(-0.0), "0");
        assert_eq!(write_number(0.0), "0");
        assert_eq!(write_number(2.5), "2.5");
        assert_eq!(write_number(-3.0), "-3");
        // A value that needs its exponent keeps it.
        let tiny = write_number(1.0e-9);
        assert_eq!(parse(&tiny).unwrap(), Json::number(1.0e-9));
    }

    #[test]
    fn a_string_escape_survives_the_round_trip() {
        let value = Json::String("quote \" backslash \\ tab \t newline \n".to_string());
        let text = value.write();
        assert_eq!(parse(&text).expect("valid"), value);
    }

    #[test]
    fn a_unicode_escape_is_decoded() {
        let parsed = parse("\"caf\\u00e9\"").expect("valid");
        assert_eq!(parsed.as_str(), Some("café"));
    }

    #[test]
    fn an_error_reports_the_line_and_column() {
        // Line 2 is `  "a": ,`, so the comma where a value belongs sits in
        // column 8.
        let error = parse("{\n  \"a\": ,\n}").expect_err("a missing value");
        assert_eq!(error.line, 2);
        assert_eq!(error.column, 8);
        assert!(
            error.to_string().starts_with("line 2, column 8:"),
            "{error}"
        );
    }

    #[test]
    fn a_trailing_comma_is_refused() {
        let error = parse("[1, 2,]").expect_err("a trailing comma");
        assert!(error.message.contains("unexpected `]`"), "{error}");
    }

    #[test]
    fn a_duplicate_key_is_refused() {
        let error = parse("{\"a\": 1, \"a\": 2}").expect_err("a duplicate key");
        assert!(error.message.contains("duplicate key"), "{error}");
    }

    #[test]
    fn empty_containers_stay_on_one_line() {
        assert_eq!(Json::object().write(), "{}\n");
        assert_eq!(Json::array().write(), "[]\n");
    }

    #[test]
    fn the_compact_form_has_no_whitespace() {
        let compact = sample().write_compact();
        assert!(!compact.contains('\n'), "{compact}");
        assert!(!compact.contains(": "), "{compact}");
        assert_eq!(parse(&compact).expect("valid"), sample());
    }
}
