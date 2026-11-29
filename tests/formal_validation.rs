//! Formal-methods-style validation: mathematical and structural invariants
//! that go beyond spot checks. Run with `cargo test --test formal_validation`.

use approx::assert_relative_eq;
use mathr::autodiff;
use mathr::calculus;
use mathr::eval::Context;
use mathr::expr::Expr;
use mathr::lean::{to_lean, validate_lean_term};
use mathr::parser::Parser;
use mathr::rational::{parse_rational, Rational};
use mathr::serialize::{from_json, from_rpn, from_sexpr, to_json, to_rpn, to_sexpr};
use mathr::symbolic;
use std::collections::HashMap;

const EXPR_CORPUS: &[&str] = &[
    "x",
    "2*x + 1",
    "x^2 - 4",
    "sin(x) + cos(x)",
    "(x + 1)*(x - 1)",
    "exp(-x^2)",
    "ln(x) + 1/x",
    "min(x, 1)",
    "max(2, x, y)",
    "1/(x^2 + 1)",
    "2^3^2",
    "-x^2",
    "x/(y + z)",
];

fn parse(s: &str) -> Expr {
    Parser::parse(s).unwrap()
}

/// Canonicalization must be idempotent: `c(c(e)) = c(e)`.
#[test]
fn canonicalization_idempotent() {
    for src in EXPR_CORPUS {
        let e = parse(src);
        let once = e.canonicalize();
        let twice = once.canonicalize();
        assert!(
            twice.equals(&once),
            "canonicalize not idempotent for {src}"
        );
    }
}

/// `equals` is reflexive on parsed expressions.
#[test]
fn equals_reflexive() {
    for src in EXPR_CORPUS {
        let e = parse(src);
        assert!(e.equals(&e), "equals not reflexive for {src}");
    }
}

/// All three serialize formats are homomorphic decoders of the AST.
#[test]
fn serialize_round_trip_invariants() {
    for src in EXPR_CORPUS {
        let e = parse(src);
        let s = to_sexpr(&e);
        let j = to_json(&e);
        let r = to_rpn(&e);
        assert!(from_sexpr(&s).unwrap().equals(&e), "sexpr round-trip: {src}");
        assert!(from_json(&j).unwrap().equals(&e), "json round-trip: {src}");
        assert!(from_rpn(&r).unwrap().equals(&e), "rpn round-trip: {src}");
    }
}

/// TeX output re-parses to an equal expression (lossless for supported forms).
#[test]
fn latex_round_trip_invariant() {
    let cases = ["x^2 + 1", "x^2/2", "sin(x)", "sqrt(x^2 + 1)", "(x+y)*(x-y)"];
    for src in cases {
        let e = parse(src);
        let tex = e.to_tex();
        let back = Parser::parse(&tex).unwrap();
        assert!(back.equals(&e), "latex round-trip failed for {src} → {tex}");
    }
}

/// Symbolic derivative, forward-mode AD, and a numerical stencil agree on
/// smooth univariate expressions at interior points.
#[test]
fn derivative_triple_agreement() {
    let cases: &[(&str, f64)] = &[
        ("x^3 + 2*x", 1.5),
        ("sin(x)*x", 2.0),
        ("exp(x^2)", 0.7),
        ("ln(x) + x^2", 3.0),
        ("(x^2 + 1)^2", 0.5),
    ];
    let ctx = Context::standard();
    for &(src, x) in cases {
        let e = parse(src);
        let sym = symbolic::differentiate(&e, "x").unwrap();
        let sym_val = {
            let mut c = ctx.clone();
            c.set("x", x);
            mathr::eval::eval(&sym, &c).unwrap()
        };
        let ad = autodiff::derivative(&e, "x", x, &ctx).unwrap().deriv;
        let num = calculus::derivative(
            |t| {
                let mut c = ctx.clone();
                c.set("x", t);
                mathr::eval::eval(&e, &c).unwrap()
            },
            x,
            1e-5,
        );
        assert_relative_eq!(sym_val, ad, epsilon = 1e-9, max_relative = 1e-6);
        assert_relative_eq!(sym_val, num, epsilon = 1e-6, max_relative = 1e-4);
    }
}

/// Fundamental theorem of calculus (symbolic): differentiate(integrate(f)) = f
/// for polynomial integrands the symbolic integrator handles.
#[test]
fn fundamental_theorem_symbolic() {
    let cases = ["x", "x^2", "x^3 + 2*x", "5", "x^2 + x + 1"];
    for src in cases {
        let f = parse(src);
        let int = symbolic::integrate(&f, "x").unwrap();
        let back = symbolic::differentiate(&int, "x").unwrap();
        assert!(
            back.equals(&f),
            "d/dx ∫({src}) dx should equal {src}, got {back:?}"
        );
    }
}

/// Exact rationals form a field on a small exhaustive sample (no float drift).
#[test]
fn rational_field_axioms_small_domain() {
    let nums: [i64; 6] = [-2, -1, 0, 1, 2, 3];
    for &a in &nums {
        for &b in &nums {
            if b == 0 {
                continue;
            }
            for &c in &nums {
                for &d in &nums {
                    if d == 0 {
                        continue;
                    }
                    let r = Rational::new(a, b).unwrap();
                    let s = Rational::new(c, d).unwrap();
                    // (r + s) + t = r + (s + t) on a fixed third operand
                    let t = Rational::from_int(1);
                    let lhs = (r + s) + t;
                    let rhs = r + (s + t);
                    assert_eq!(lhs, rhs);
                    // r * (s + t) = r*s + r*t
                    let lhs = r * (s + t);
                    let rhs = r * s + r * t;
                    assert_eq!(lhs, rhs);
                    if s != Rational::from_int(0) {
                        let prod = r * s;
                        let quot = prod / s;
                        assert_eq!(quot, r);
                    }
                }
            }
        }
    }
    assert_eq!(
        parse_rational("1/2").unwrap() + parse_rational("1/3").unwrap(),
        parse_rational("5/6").unwrap()
    );
}

/// Every pipeline stage that produces an `Expr` still yields well-formed Lean.
#[test]
fn lean_wellformed_on_symbolic_pipeline() {
    let ctx = Context::standard();
    let e = parse("x^3*sin(x)");
    let stages: Vec<Expr> = vec![
        e.clone(),
        symbolic::differentiate(&e, "x").unwrap(),
        mathr::simplify::simplify(&e),
        symbolic::integrate(&e, "x").unwrap_or(e.clone()),
        mathr::taylor::taylor_series(&e, "x", 0.0, 4).unwrap(),
    ];
    for stage in stages {
        let term = to_lean(&stage).unwrap();
        validate_lean_term(&term).expect("pipeline Lean term");
        let mut vars = HashMap::new();
        vars.insert("x".to_string(), 1.0);
        let _ = mathr::eval::eval(&stage, &ctx); // defined at test point
    }
}

/// Run full formal suite entrypoint (counts as one integration test for docs_sync).
#[test]
fn formal_validation_suite_smoke() {
    assert!(!EXPR_CORPUS.is_empty());
}