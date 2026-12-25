from decimal import Decimal, ROUND_HALF_EVEN, localcontext
from fractions import Fraction
import ast
import re
import subprocess
import sys


def invoke(*arguments, input=None, binary=False):
    return subprocess.run([sys.argv[1], *arguments], input=input, text=not binary,
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)


overview = invoke("--help")
assert overview.returncode == 0 and "help COMMAND" in overview.stdout and not overview.stderr, overview
for command, syntax in [("diff", "EXPR VAR"), ("integrate", "EXPR VAR [LOWER UPPER]"),
                        ("series", "EXPR VAR ORDER"), ("ode_ivp", "--initial-state"),
                        ("eval", "approximate(EXPR,DIGITS)"), ("det", "matrix(2,2,1,2,3,4)"),
                        ("tensor_from_flat", "tensor(vector(2,2,3)"), ("tensor_norm", "tensor_norm -"),
                        ("tensor_sum_axis", "tensor_sum_axis - --axes 'vector(0,2)' --keepdims false"),
                        ("asymptotic_series", "positive infinity")]:
    topic = invoke("help", command)
    local = invoke(command, "--help")
    assert topic.returncode == local.returncode == 0 and topic.stdout == local.stdout, (topic, local)
    assert f"lmcas_cli {command} " in topic.stdout and syntax in topic.stdout and not topic.stderr, topic
for args in [(), ("missing",), ("help", "missing"), ("differentiate", "x", "x"), ("diff", "x"),
             ("diff", "x", "--variable", "x"), ("diff", "x", "x+1"), ("diff", "x", "x", "--at"),
             ("integrate", "t", "t", "1"), ("integrate", "t", "t", "1", "2", "--at", "0"),
             ("limit", "x", "x", "0", "--side", "left", "--domain", "complex"),
             ("limit", "x", "x", "0", "--side", "invalid"), ("eval", "x", "--precision", "0"),
             ("eval", "x", "--precision", "5", "--precision", "4"), ("solve", "x"),
             ("eval", "x", "--precision", "30junk"), ("eval", "x", "--mode", "step"),
             ("asymptotic_series", "1/x", "x", "-1"), ("asymptotic_series", "1/x", "x", "--order", "5"),
             ("tensor_norm", "tensor(vector(2),1,2)", "--axis", "0", "--axes", "vector(0)"),
             ("series", "x", "x", "-1"), ("series", "x", "x", "2junk"), ("series", "x", "x", "2", "--order", "1")]:
    bad = invoke(*args)
    assert bad.returncode == 2 and not bad.stdout and 1 <= len(bad.stderr.splitlines()) <= 3, bad
    assert "usage: lmcas_cli" in bad.stderr, bad
for args, expected in [(("eval", "x+x"), "(2*x)"), (("simplify", "x/x"), "conditional(1,nonzero(x))"),
                       (("diff", "t^2", "t", "--at", "-3"), "-6"),
                       (("diff", "sin(x)^2", "x"), "((2*sin(x))*cos(x))"),
                       (("diff", "sin(t)", "t", "--domain", "real"), "cos(t)"),
                       (("diff", "x^2", "x", "--domain", "complex"), "(2*x)"),
                       (("integrate", "x^2", "x", "0", "1"), "1/3"),
                       (("solve", "x^2-1", "x"), "{-1, 1}"), (("solve", "x^2=1", "x"), "{-1, 1}"),
                       (("solve", "t^2 == 1", "t"), "{-1, 1}"), (("solve", "x^2+1", "x"), "{}"),
                       (("solve", "x^2+1", "x", "--domain", "complex"), "{complex(0,-1), complex(0,1)}"),
                       (("solve", "(x/x)*x=0", "x"), "{}"), (("solve", "x-x", "x"), "R"),
                       (("solve", "(x/x)*x=0", "x", "--domain", "complex"), "{}"),
                       (("solve", "(a/a)*x=0", "x"), "conditional({0},nonzero(a))"),
                       (("solve", "(a/a)*x=0", "x", "--domain", "complex"), "conditional({0},nonzero(a))"),
                       (("solve", "x-x", "x", "--domain", "complex"), "C"),
                       (("solve", "exp(x)=-1", "x", "--domain", "complex"),
                        "{(complex(0,1)*(((2*k_local)+1)*acos(-1))) | k_local in Z}"),
                       (("solve", "exp(x^2)=-1", "x", "--domain", "complex"), "{x in C | exp((x^2)) = -1}"),
                       (("roots", "(x-1)^3", "x"), "finite_solutions(root(1,3))")]:
    result = invoke(*args)
    assert result.returncode == 0 and result.stdout.strip() == expected and not result.stderr, result
piped = invoke("solve", "-", "x", input="x = 1/3\n")
assert piped.returncode == 0 and piped.stdout.strip() == "{1/3}", piped
invalid = invoke("solve", "x=1=2", "x")
assert invalid.returncode == 1 and "InvalidArgument" in invalid.stderr and not invalid.stdout, invalid


def fields(text):
    separator = b":" if isinstance(text, bytes) else ":"
    while text:
        length, body = text.split(separator, 1)
        size = int(length)
        assert len(body) >= size
        yield body[:size]
        text = body[size:]


def graph(encoded):
    header = b"LMCAS-GRAPH/1;" if isinstance(encoded, bytes) else "LMCAS-GRAPH/1;"
    assert encoded.startswith(header)
    document = list(fields(encoded[len(header):]))
    count = int(document[0])
    assert len(document) == count + 2
    nodes = [list(fields(record)) for record in document[1:count + 1]]
    return nodes, nodes[int(document[-1])]


def number_payload(node):
    assert node[0] == "N" and node[1].startswith("N1A")
    precision, payload = fields(node[1][3:])
    return Decimal(payload), int(precision)


def complex_payload(encoded):
    nodes, root = graph(encoded)
    assert root[:2] == ["C", "2"]
    return [number_payload(nodes[int(index)]) for index in root[2:]]


def rational_text(value):
    return str(value.numerator) if value.denominator == 1 else f"rational({value.numerator},{value.denominator})"


def rounded(value):
    with localcontext() as context:
        context.prec = 15
        context.rounding = ROUND_HALF_EVEN
        return Decimal(value.numerator) / Decimal(value.denominator)

encoded = invoke("encode", "1.00")
assert encoded.returncode == 0, encoded.stderr
decoded = invoke("decode", "-", input=encoded.stdout)
assert decoded.returncode == 0, decoded.stderr
assert decoded.stdout.strip() == "1.00", decoded.stdout
local = invoke("eval", "approximate(1.2345,3)*2+approximate(1,15)", "--status")
assert local.returncode == 0, local.stderr
assert local.stdout.strip() == "3.46", local.stdout
assert re.search(r"status=0x1040\b", local.stderr), local.stderr
invalid = invoke("decode", "legacy:1")
assert invalid.returncode != 0 and invalid.stderr.startswith("CorruptEncoding"), invalid

for expression, expected in [
    ("infinity(1)", "infinity(1)"),
    ("infinity(-1)", "infinity(-1)"),
    ("-infinity(-1)", "infinity(1)"),
    ("infinity(1)+3", "infinity(1)"),
    ("infinity(1)^0", "1"),
    ("exp(infinity(-1))", "0"),
]:
    result = invoke("eval", expression)
    assert result.returncode == 0 and result.stdout.strip() == expected, (expression, result)

encoded_infinity = invoke("encode", "approximate(precision=100,value=infinity(-1))", "--status")
assert encoded_infinity.returncode == 0, encoded_infinity.stderr
infinity_record = graph(encoded_infinity.stdout)[1]
assert infinity_record[0] == "N" and infinity_record[1].startswith("N1S"), infinity_record
assert list(fields(infinity_record[1][3:])) == ["-1", "100"], infinity_record
assert re.search(r"status=0x0000\b", encoded_infinity.stderr), encoded_infinity.stderr
decoded_infinity = invoke("decode", "-", input=encoded_infinity.stdout)
assert decoded_infinity.returncode == 0 and decoded_infinity.stdout.strip() == "infinity(-1)", decoded_infinity

for expression in ["infinity(1)-infinity(1)", "0*infinity(1)", "infinity(1)/infinity(-1)",
                   "sin(infinity(1))", "complex(infinity(1),0)"]:
    result = invoke("eval", expression)
    assert result.returncode != 0 and result.stderr.startswith("Domain"), (expression, result)

for expression in [
    "approximate(1.2345,3)",
    "approximate(1.2345,precision=3)",
    "approximate(value=1.2345,precision=3)",
    "approximate(precision=3,value=1.2345)",
    "approximate( precision = 6/2, value = 1.2345 )",
    "approximate(1.2345,2^2-1)",
    "approximate(1.2345,3.00)",
    "approximate(1.2345,approximate(3,15))",
    "approximate(1.2345,complex(3,0))",
    "approximate(1.2345,complex(approximate(3,15),approximate(-0.0,15)))",
]:
    result = invoke("encode", expression)
    assert result.returncode == 0, (expression, result.stderr)
    assert number_payload(graph(result.stdout)[1]) == (Decimal("1.23"), 3), result.stdout

for expression in [
    "approximate(x,9007199254740993)",
    "approximate(precision=9007199254740992+1,value=x)",
    "approximate(x,approximate(9007199254740993,20))",
]:
    result = invoke("eval", expression)
    assert result.returncode == 0, (expression, result.stderr)
    assert result.stdout.strip() == "approximate(x,9007199254740993)", result.stdout

for expression in [
    "approximate()", "approximate(x)", "approximate(value=x)", "approximate(precision=3)",
    "approximate(x,3,4)", "approximate(x,precision=3,precision=4)",
    "approximate(x,value=x)", "approximate(value=x,value=x)",
    "approximate(precision=3,precision=4)", "approximate(x,digits=3)",
    "approximate(digits=3,value=x)", "approximate(value=x,3)", "approximate(precision=3,x)",
    "approximate(x,0)", "approximate(x,-1)", "approximate(x,-9223372036854775808)",
    "approximate(x,1/2)", "approximate(x,3.0000000000000000001)",
    "approximate(x,approximate(3.1,15))", "approximate(x,p)",
    "approximate(x,complex(3,1))", "approximate(x,vector(3))",
    'evalf(1/3,15,mode="other")', "evalf(1/3,0)",
]:
    result = invoke("eval", expression)
    assert result.returncode != 0 and result.stderr.startswith("InvalidArgument at byte "), (expression, result)

for expression in [
    "approximate(x,9223372036854775808)",
    "approximate(x,-9223372036854775809)",
    "approximate(x,approximate(9223372036854775808,20))",
]:
    result = invoke("eval", expression)
    assert result.returncode != 0 and result.stderr.startswith("NumericalRange"), (expression, result)

for expression, code in [
    ("approximate(precision=1/0,value=undeclared_function(1))", "Domain"),
    ("approximate(value=undeclared_function(1),precision=1/0)", "UnknownName"),
    ("approximate(precision=0,value=1/0)", "Domain"),
    ("approximate(precision=1/2,value=1/0)", "Domain"),
    ("approximate(precision=9223372036854775808,value=1/0)", "Domain"),
    ("approximate(digits=3,value=1/0)", "Domain"),
    ("approximate(value=x,value=1/0)", "Domain"),
    ("approximate(value=x,1/0)", "Domain"),
    ("approximate(x,3,1/0)", "Domain"),
    ("approximate(x,3,4,1/0)", "Domain"),
    ("approximate(1/0)", "Domain"),
]:
    result = invoke("eval", expression)
    assert result.returncode != 0 and result.stderr.startswith(code), (expression, result)

for expression, name in [
    ('symbol("")', b""),
    ('symbol("a b")', b"a b"),
    (r'symbol("a\x00\x0A\x0D\x1A\xFF\"\\")', b'a\x00\n\r\x1a\xff"\\'),
    ('symbol("pi")', b"pi"),
    ('symbol("I")', b"I"),
]:
    result = invoke("encode", expression, binary=True)
    assert result.returncode == 0, result.stderr
    assert graph(result.stdout)[1] == [b"S", name]
    restored = invoke("decode", "-", input=result.stdout, binary=True)
    assert restored.returncode == 0, restored.stderr
    assert restored.stdout.decode("ascii").strip() == expression, restored.stdout
    evaluated = invoke("eval", expression)
    assert evaluated.returncode == 0 and evaluated.stdout.strip() == expression, evaluated

for expression, name, arity in [
    ('call("",0)', b"", 0),
    ('call("f",0)', b"f", 0),
    ('call("sin",1,x)', b"sin", 1),
    (r'call("a\x00\x0A\x0D\x1A\xFF\"\\",2,x,1)', b'a\x00\n\r\x1a\xff"\\', 2),
]:
    result = invoke("encode", expression, binary=True)
    assert result.returncode == 0, result.stderr
    nodes, root = graph(result.stdout)
    assert root[:4] == [b"U", name, str(arity).encode(), str(arity).encode()], root
    assert len(root[4:]) == arity, root
    if arity:
        assert nodes[int(root[4])] == [b"S", b"x"], nodes
    restored = invoke("decode", "-", input=result.stdout, binary=True)
    assert restored.returncode == 0, restored.stderr
    assert restored.stdout.decode("ascii").strip() == expression, restored.stdout
    evaluated = invoke("eval", expression)
    assert evaluated.returncode == 0 and evaluated.stdout.strip() == expression, evaluated

builtin = invoke("encode", "sin(x)")
assert builtin.returncode == 0, builtin.stderr
assert graph(builtin.stdout)[1][:3] == ["F", "sin", "1"]
for source, expected in [
        ("sin(pi)", "0"), ("sin(pi/6)", "1/2"), ("sin(acos(-1)/6)", "1/2"),
        ("log(2)", "ln(2)"), ("exp2(5)", "32"), ("Si(0)", "0"), ("lgamma(1)", "0"),
        ("log(64,4)", "3"), ("log(81,3)", "4"), ("log(1/8,2)", "-3"), ("log(2,2)", "1"),
        ("log(27,9)", "3/2"), ("log(exp(1))", "1"), ("exp(log(2))", "2"),
        ("x+x", "(2*x)"), ("x*x", "(x^2)"), ("x-x", "0"), ("nary_add(x,x,x)", "(3*x)"),
        ("sqrt(8)", "(2*sqrt(2))"), ("sqrt(-1)", "complex(0,1)")]:
    result = invoke("eval", source)
    assert result.returncode == 0 and result.stdout.strip() == expected, (source, result)
for source, expected in [("log(8,2)", "3"), ("log2(8)", "3"), ("log(2,4)", "0.5"),
                         ("log(2)", "0.693147180559945"), ("sin(pi)", "0")]:
    result = invoke("eval", source, "--precision", "15")
    assert result.returncode == 0 and Decimal(result.stdout) == Decimal(expected), (source, result)
for source in ["log(8,0)", "log(8,1)", "log(0,2)", "exp(log(0))"]:
    result = invoke("eval", source)
    assert result.returncode == 1 and not result.stdout and result.stderr.startswith("Domain"), result
principal = invoke("eval", "log(exp(complex(0,4)))", "--precision", "30")
assert principal.returncode == 0 and principal.stdout.startswith("complex("), principal
real, imaginary = map(Decimal, principal.stdout.strip()[8:-1].split(","))
assert abs(real) < Decimal("1e-28") and abs(imaginary + Decimal("2.28318530717958647692528676656")) < Decimal("1e-28"), principal

logarithm = invoke("eval", "log(8,2)", "--precision", "30", "--status")
assert logarithm.returncode == 0 and Decimal(logarithm.stdout) == 3, logarithm
assert re.search(r"status=0x0000\b", logarithm.stderr), logarithm
for mode, expected in [("final", "3"), ("step", "2.99999999999999999999999999999")]:
    result = invoke("eval", f'evalf(log(8,2),30,mode="{mode}")')
    assert result.returncode == 0 and Decimal(result.stdout) == Decimal(expected), (mode, result)

# At 45 digits the tail after 2^-100 is too small to affect final rounding.
with localcontext() as context:
    context.prec = 45
    zeta_final = Decimal(1) + Decimal(2) ** -100
zeta_step = Decimal("1.00000000000000000000000000000078886090522103")
for args, expected in [
    (("zeta(100)", "--precision", "45"), zeta_final),
    (('evalf(zeta(100),45,mode="step")',), zeta_step),
    (('evalf(zeta(100),45,mode="final")',), zeta_final),
    (("evalf(zeta(100),45)",), zeta_final),
]:
    result = invoke("eval", *args, "--status")
    assert result.returncode == 0 and Decimal(result.stdout) == expected, result
    assert re.search(r"status=0x1040\b", result.stderr), result

for source, atom, replacement, expected in [
        ("x^(8/3)", "x", "8", "256"), ("(-1)^n", "n", "2", "1"),
        ("(-2/3)^n", "n", "3", "-8/27"), ("x/(3/4)", "x", "2", "8/3")]:
    encoded = invoke("encode", source)
    assert encoded.returncode == 0, encoded
    shown = invoke("decode", "-", input=encoded.stdout)
    assert shown.returncode == 0, shown
    result = invoke("eval", f"evalf({shown.stdout.strip().replace(atom, replacement)},15)")
    assert result.returncode == 0 and Decimal(result.stdout) == rounded(Fraction(expected)), (shown, result)
unknown = invoke("eval", "undeclared_function(1)")
assert unknown.returncode != 0 and unknown.stderr.startswith("UnknownName"), unknown
for expression in [r'symbol("\q")', r'symbol("\x1")', 'call("f",1)', 'call("f",0,x)']:
    result = invoke("eval", expression)
    assert result.returncode != 0 and result.stderr.startswith("InvalidArgument at byte "), result
bad_escape = invoke("eval", r'symbol("\q")')
assert bad_escape.stderr.startswith("InvalidArgument at byte 9:"), bad_escape.stderr
malformed = invoke("decode", "-", input=b"LMCAS-GRAPH/1;1:112:1:U1:f1:11:01:0", binary=True)
assert malformed.returncode != 0 and malformed.stderr.startswith(b"CorruptEncoding"), malformed

unit = Fraction(1)
delta = Fraction(1, 2**52)
cases = [
    (unit + delta, unit, unit - delta, unit, 1),
    (Fraction(3 * 2**1022), Fraction(2**1022), Fraction(11, 8), Fraction(1, 2), 3),
]
for ar, ai, br, bi, approximate_component in cases:
    operands = [rational_text(value) for value in (ar, ai, br, bi)]
    operands[approximate_component] = f"approximate({operands[approximate_component]},15)"
    expression = f"complex({operands[0]},{operands[1]})*complex({operands[2]},{operands[3]})"
    result = invoke("encode", expression, "--status")
    assert result.returncode == 0, result.stderr
    assert complex_payload(result.stdout) == [(rounded(ar * br - ai * bi), 15), (rounded(ar * bi + ai * br), 15)]
    assert re.search(r"status=0x1040\b", result.stderr), result.stderr

# Exact-rational interval references also exercise the public SDK entrypoint
# in test_functions.cpp; here the CLI parser and machine output share that contract.
for exponent, real, imaginary in [
    ("0.999999999999999", "-2.00000000000000", "6.28318530717958e-15"),
    ("1.00000000000001", "-2.00000000000001", "-6.28318530717963e-14"),
    ("1.00000000000002", "-2.00000000000003", "-1.25663706143593e-13"),
]:
    for expression in [f"(-2)^approximate({exponent},15)", f"approximate((-2)^{exponent},15)"]:
        result = invoke("encode", expression, "--status")
        assert result.returncode == 0, result.stderr
        assert complex_payload(result.stdout) == [(Decimal(real), 15), (Decimal(imaginary), 15)]
        assert re.search(r"status=0x1040\b", result.stderr), result.stderr

integer_power = invoke("encode", "(-2)^approximate(1.00000000000000,15)", "--status")
assert integer_power.returncode == 0, integer_power.stderr
assert number_payload(graph(integer_power.stdout)[1]) == (Decimal(-2), 15)
assert re.search(r"status=0x0000\b", integer_power.stderr), integer_power.stderr

for expression, lower, upper, expected in [
    ("x^-2", "1", "2", Decimal("0.5")),
    ("x^(-1/2)", "0", "1", Decimal(2)),
]:
    result = invoke("integrate", expression, "x", lower, upper, "--precision", "15")
    assert result.returncode == 0 and Decimal(result.stdout.strip()) == expected, result
integral_approximation = invoke("encode", "approximate(integral(x,0,1,x),15)")
assert integral_approximation.returncode == 0, integral_approximation.stderr
assert number_payload(graph(integral_approximation.stdout)[1]) == (Decimal("0.5"), 15)
divergent = invoke("integrate", "x^-2", "x", "-1", "1")
assert divergent.returncode == 0 and divergent.stdout.strip() == "infinity(1)", divergent
undefined_integral = invoke("integrate", "1/x", "x", "-1", "1")
assert undefined_integral.returncode != 0 and undefined_integral.stderr.startswith("Domain"), undefined_integral
assert "diverges" in undefined_integral.stderr, undefined_integral
conditional_integral = invoke("integrate", "y*x", "x", "0", "1")
assert conditional_integral.returncode == 0, conditional_integral.stderr
assert conditional_integral.stdout.startswith("conditional(") and "real(y)" in conditional_integral.stdout, conditional_integral
unresolved_integral = invoke("integrate", 'call("unknown",1,x)', "x", "0", "1")
assert unresolved_integral.returncode == 0 and unresolved_integral.stdout.startswith("unevaluated(integral("), unresolved_integral
integral_record = invoke("encode", "integral(x,0,x,x)")
assert integral_record.returncode == 0, integral_record.stderr
assert graph(integral_record.stdout)[1][:3] == ["I", "x", "3"]

for command, expected in [
        (["integrate", "sqrt(1+cos(x)^2)", "x", "0", "pi"], "(2*elliptic_e(-1))"),
        (["integrate", "1/(1+cos(x)^2)", "x", "0", "pi/2"], "(acos(-1)/(2*sqrt(2)))"),
        (["arc_length", "sin(x)", "--integration-domain", "vector(x,0,pi)"], "(2*elliptic_e(-1))"),
        (["limit", "sin(x)^tan(x)", "x", "pi/2"], "1"),
        (["limit", "(2/pi*atan(x))^x", "x", "infinity(1)"], "exp((-2*(1/acos(-1))))"),
        (["ode_reduce", "sin(2*y)/2", "--variable", "x", "--variable", "y", "--variable", "v",
          "--initial-time", "0", "--initial-state", "vector(pi/2,1)"],
         "branches(conditional(explicit(local,(2*atan(exp(x)))),real(x)))")]:
    result = invoke(*command)
    assert result.returncode == 0 and result.stdout.strip() == expected, (command, result)

for domain, point, body, expected in [
    ("complex", "2", "x^2", "4"),
    ("complex", "0", "sin(x)", "1"),
    ("real", "-1", "abs(x)", "-1"),
    ("real", "-1", "ln(x)", "-1"),
]:
    result = invoke("diff", body, "x", "--domain", domain, "--at", point)
    assert result.returncode == 0 and result.stdout.strip() == expected, result
complex_absolute = invoke("diff", "abs(x)", "x", "--domain", "complex", "--at", "1")
assert complex_absolute.returncode != 0 and complex_absolute.stderr.startswith("Domain"), complex_absolute
unknown_derivative = invoke("diff", "abs(x)", "x")
assert unknown_derivative.returncode == 0 and unknown_derivative.stdout.startswith("unevaluated(derivative("), unknown_derivative
derivative_record = invoke("encode", 'derivative("complex",x,x,x^2)')
assert derivative_record.returncode == 0, derivative_record.stderr
assert graph(derivative_record.stdout)[1][:4] == ["D", "x", "complex", "2"]
expanded = invoke("expand", "(x+1)*(x-1)")
assert expanded.returncode == 0, expanded.stderr
expanded_at_two = invoke("eval", expanded.stdout.strip().replace("x", "2"))
assert expanded_at_two.returncode == 0 and expanded_at_two.stdout.strip() == "3", expanded_at_two

determinant = invoke("det", "matrix(2,2,1,2,3,4)")
assert determinant.returncode == 0 and determinant.stdout.strip() == "-2", determinant
for source in ["det(matrix(2,2,1,2,3,4))", "tensor_from_flat(vector(1,2),vector(2))"]:
    rejected = invoke("eval", source)
    assert rejected.returncode == 1 and not rejected.stdout and rejected.stderr.startswith("UnknownName"), rejected


def matrix_numbers(text):
    text = text.strip()
    assert text.startswith("matrix(") and text.endswith(")"), text
    components = text[7:-1].split(",")
    return (int(components[0]), int(components[1])), [Decimal(x) for x in components[2:]]


for mode, source, extra, shape, expected in [
    ("inv", "matrix(2,2,2,1,1,1)", [], (2, 2), [1, -1, -1, 2]),
    ("det", "matrix(2,2,2,1,1,1)", [], None, [1]),
    ("rank", "matrix(2,2,1,2,2,4)", [], None, [1]),
    ("rref", "matrix(1,2,3,1)", [], (1, 2), [1, Fraction(1, 3)]),
    ("nullspace", "matrix(2,2,1,0,0,1)", [], (2, 0), []),
    ("solve_left", "matrix(2,2,2,1,1,1)", ["--right", "matrix(2,2,1,2,3,4)"], (2, 2), [-2, -2, 5, 6]),
    ("solve_right", "matrix(2,2,1,2,3,4)", ["--right", "matrix(2,2,2,1,1,1)"], (2, 2), [-1, 3, -1, 5]),
    ("matmul", "matrix(1,3,approximate(1000000,3),1,-1000000)",
     ["--right", "matrix(3,1,1,1,1)"], (1, 1), [1]),
]:
    result = invoke(mode, source, *extra, "--precision", "40")
    assert result.returncode == 0, result
    if shape is None:
        actual = [Decimal(result.stdout.strip())]
    else:
        actual_shape, actual = matrix_numbers(result.stdout)
        assert actual_shape == shape, (mode, actual_shape, shape)
    with localcontext() as reference:
        reference.prec = 40
        wanted = [Decimal(Fraction(x).numerator) / Decimal(Fraction(x).denominator) for x in expected]
    assert actual == wanted, (mode, actual, wanted)

rounded_row = invoke("rref", "matrix(1,2,approximate(3,15),1)")
assert rounded_row.returncode == 0, rounded_row
actual_shape, actual = matrix_numbers(rounded_row.stdout)
assert actual_shape == (1, 2) and actual == [Decimal(1), Decimal("0.333333333333333")], rounded_row
for mode, source, extra, expected in [
    ("inv", "matrix(1,1,3)", [], "matrix(1,1,1/3)"),
    ("rref", "matrix(1,2,3,1)", [], "matrix(1,2,1,1/3)"),
    ("rank", "matrix(1,2,3,1)", [], "1"),
    ("nullspace", "matrix(1,2,3,1)", [], "matrix(2,1,-1/3,1)"),
    ("solve_left", "matrix(1,1,3)", ["--right", "matrix(1,2,1,2)"], "matrix(1,2,1/3,2/3)"),
    ("solve_right", "matrix(2,1,1,2)", ["--right", "matrix(1,1,3)"], "matrix(2,1,1/3,2/3)"),
]:
    result = invoke(mode, source, *extra)
    reference = invoke("eval", expected)
    assert result.returncode == reference.returncode == 0, (result, reference)
    assert result.stdout == reference.stdout, (mode, result.stdout, reference.stdout)

for mode, source, extra, shape, expected in [
    ("inv", "matrix(1,1,approximate(3,15))", [], (1, 1), ["0.333333333333333"]),
    ("rref", "matrix(1,2,approximate(3,15),1)", ["--precision", "40"],
     (1, 2), ["1", "0.333333333333333"]),
    ("nullspace", "matrix(1,2,approximate(3,15),1)", [],
     (2, 1), ["-0.333333333333333", "1"]),
    ("solve_left", "matrix(1,1,approximate(3,15))", ["--right", "matrix(1,2,approximate(1,20),2)"],
     (1, 2), ["0.33333333333333333333", "0.66666666666666666667"]),
    ("solve_right", "matrix(2,1,approximate(1,20),2)", ["--right", "matrix(1,1,approximate(3,15))"],
     (2, 1), ["0.33333333333333333333", "0.66666666666666666667"]),
    ("inv", "matrix(2,2,1001,1000,1000,approximate(999,3))", [],
     (2, 2), ["-999", "1000", "1000", "-1000"]),
    ("rref", "matrix(2,2,1001,1000,1000,approximate(999,3))", [],
     (2, 2), ["1", "0", "0", "1"]),
    ("nullspace", "matrix(2,2,1001,1000,1000,approximate(999,3))", [], (2, 0), []),
    ("solve_left", "matrix(2,2,1001,1000,1000,approximate(999,3))",
     ["--right", "matrix(2,1,0,1)"], (2, 1), ["1000", "-1000"]),
    ("solve_right", "matrix(1,2,0,1)",
     ["--right", "matrix(2,2,1001,1000,1000,approximate(999,3))"], (1, 2), ["1000", "-1000"]),
]:
    result = invoke(mode, source, *extra)
    assert result.returncode == 0, (mode, result)
    actual_shape, actual = matrix_numbers(result.stdout)
    assert actual_shape == shape and actual == [Decimal(x) for x in expected], (mode, result)

for source, expected in [
    ("matrix(2,2,1001,1000,1000,approximate(999,3))", "2"),
    ("matrix(2,2,1,1,1,approximate(1.00000000000001,15))", "2"),
    ("matrix(2,2,approximate(3,15),1,6,2)", "1"),
]:
    result = invoke("rank", source)
    assert result.returncode == 0 and result.stdout.strip() == expected, result

rank_cases = invoke("rank", "matrix(1,1,x)")
assert rank_cases.returncode == 0 and rank_cases.stdout.startswith("rank_cases("), rank_cases
assert "conditional(0," in rank_cases.stdout and "conditional(1," in rank_cases.stdout, rank_cases

for mode, source, extra in [
    ("inv", "matrix(1,1,x)", []),
    ("rref", "matrix(1,1,x)", []),
    ("nullspace", "matrix(1,1,x)", []),
    ("solve_left", "matrix(1,1,x)", ["--right", "matrix(1,1,1)"]),
    ("solve_right", "matrix(1,1,1)", ["--right", "matrix(1,1,x)"]),
]:
    result = invoke(mode, source, *extra)
    arguments_text = source + ("," + extra[1] if extra else "")
    assert result.returncode == 0 and result.stdout.strip() == (
        f"unevaluated({mode}({arguments_text}))"), result
for mode, source, extra in [
    ("inv", "matrix(2,2,approximate(3,15),1,6,2)", []),
    ("solve_left", "matrix(2,2,approximate(3,15),1,6,2)", ["--right", "matrix(2,2,1,0,0,1)"]),
    ("solve_right", "matrix(2,2,1,0,0,1)", ["--right", "matrix(2,2,approximate(3,15),1,6,2)"]),
]:
    result = invoke(mode, source, *extra)
    assert result.returncode != 0 and result.stderr.startswith("Domain"), (mode, result)
unknown_matrix = invoke("solve_left", "matrix(1,1,x)", "--right", "matrix(1,1,1)", "--precision", "15")
assert unknown_matrix.returncode == 0 and unknown_matrix.stdout.strip() == (
    "unevaluated(approximate(solve_left(matrix(1,1,x),matrix(1,1,1)),15))"), unknown_matrix
singular_matrix = invoke("inv", "matrix(2,2,1,2,2,4)")
assert singular_matrix.returncode != 0 and singular_matrix.stderr.startswith("Domain"), singular_matrix
missing_right = invoke("solve_right", "matrix(1,1,1)")
assert missing_right.returncode == 2, missing_right
rounded_record = invoke("encode", "round_result(x/3,15)")
assert rounded_record.returncode == 0 and graph(rounded_record.stdout)[1][:3] == ["Q", "15", "1"], rounded_record


def arguments(text):
    body = text[text.index("(") + 1:-1]
    result, start, depth = [], 0, 0
    for index, character in enumerate(body):
        if character == "(":
            depth += 1
        elif character == ")":
            depth -= 1
        elif character == "," and depth == 0:
            result.append(body[start:index])
            start = index + 1
    if body:
        result.append(body[start:])
    return result


for source, domain, expected in [
    ("x-x", "real", "all_solutions(real)"),
    ("x-x", "complex", "all_solutions(complex)"),
    ("3", "complex", "no_solutions"),
    ("x^2+1", "real", "no_solutions"),
    ("x^2+1", "complex", "finite_solutions(root(complex(0,-1),1),root(complex(0,1),1))"),
    ("(x-1)^3", "complex", "finite_solutions(root(1,3))"),
    ("a*x-1", "complex", "unevaluated(roots(((a*x)-1),x,complex))"),
]:
    result = invoke("roots", source, "x", "--domain", domain)
    assert result.returncode == 0 and result.stdout.strip() == expected, (source, result)

root_result = invoke("roots", "x^2-2", "x", "--domain", "real", "--precision", "100", "--status")
assert root_result.returncode == 0, root_result
with localcontext() as context:
    context.prec = 100
    square_root = Decimal(2).sqrt()
root_fields = [arguments(root) for root in arguments(root_result.stdout.strip())]
assert root_fields == [[str(square_root.copy_negate()), "1"], [str(square_root), "1"]], root_result
assert re.search(r"status=0x1040\b", root_result.stderr), root_result
for options in [(), ("--variable", "x"), ("--domain", "real"), ("x", "--domain", "invalid"),
                ("x", "--domain", "real", "--domain", "complex")]:
    assert invoke("roots", "x^2-1", *options).returncode == 2

source = "-7/9*(x+y+1)^2*(x-y+2)"
factored = invoke("factor", source, "x", "y", "--status")
assert factored.returncode == 0, factored
factor_fields = arguments(factored.stdout.strip())
assert factored.stdout.startswith("factorization(") and factor_fields[0] == "complete", factored
reconstruction = f"({factor_fields[1]})*({factor_fields[2]})"
for factor in factor_fields[3:]:
    polynomial, multiplicity = arguments(factor)
    reconstruction += f"*({polynomial})^({multiplicity})"
residual = invoke("expand", f"({reconstruction})-({source})")
assert residual.returncode == 0 and residual.stdout.strip() == "0", residual
assert re.search(r"status=0x0000\b", factored.stderr), factored
inferred = invoke("factor", "x^2-1")
assert inferred.returncode == 0 and inferred.stdout.startswith("factorization(complete,"), inferred
assert inferred.stdout.count("factor(") == 2, inferred
guarded_factor = invoke("factor", "(a/a)*(x-1)^2", "x")
assert guarded_factor.returncode == 0 and guarded_factor.stdout.startswith("conditional(factorization(complete,"), guarded_factor
assert guarded_factor.stdout.strip().endswith(",2)),nonzero(a))"), guarded_factor
unsupported_factor = invoke("factor", "sin(x)", "x")
assert unsupported_factor.returncode == 0 and unsupported_factor.stdout.strip() == "unevaluated(factor(sin(x),x))", unsupported_factor
assert invoke("factor", "x^2-1", "x", "--precision", "15").returncode == 2

collection = invoke("encode", "finite_set(2,1,2)")
assert collection.returncode == 0, collection
nodes, set_record = graph(collection.stdout)
assert set_record[:2] == ["E", "2"], set_record
roundtrip_collection = invoke("decode", "-", input=collection.stdout)
assert roundtrip_collection.returncode == 0, roundtrip_collection
reencoded_collection = invoke("encode", roundtrip_collection.stdout.strip())
assert reencoded_collection.returncode == 0 and reencoded_collection.stdout == collection.stdout, reencoded_collection
rounded_collection = invoke("eval", "finite_set(1.11,1.12)", "--precision", "1")
assert rounded_collection.returncode == 0 and rounded_collection.stdout.strip() == "finite_set(1)", rounded_collection


def endpoint(text):
    if text == "infinity(-1)":
        return Decimal("-Infinity")
    if text == "infinity(1)":
        return Decimal("Infinity")
    if text.startswith("rational("):
        numerator, denominator = arguments(text)
        return Fraction(int(numerator), int(denominator))
    return Fraction(text)


def intervals(text):
    assert text.startswith("interval_union("), text
    result = []
    for item in arguments(text):
        assert item.startswith("interval("), item
        lower, upper, lower_closed, upper_closed = arguments(item)
        assert lower_closed in ("0", "1") and upper_closed in ("0", "1"), item
        result.append((endpoint(lower), endpoint(upper), int(lower_closed), int(upper_closed)))
    return result


negative_infinity, positive_infinity = Decimal("-Infinity"), Decimal("Infinity")
for source, relation, expected in [
    ("x^2-1", "gt", [(negative_infinity, -1, 0, 0), (1, positive_infinity, 0, 0)]),
    ("x^2-1", "ge", [(negative_infinity, -1, 0, 1), (1, positive_infinity, 1, 0)]),
    ("x^2-1", "lt", [(-1, 1, 0, 0)]),
    ("x^2-1", "le", [(-1, 1, 1, 1)]),
    ("x/x", "ge", [(negative_infinity, 0, 0, 0), (0, positive_infinity, 0, 0)]),
    ("0", "lt", []),
    ("2", "gt", [(negative_infinity, positive_infinity, 0, 0)]),
]:
    result = invoke("inequality", source, "--variable", "x", "--relation", relation, "--status")
    assert result.returncode == 0 and intervals(result.stdout.strip()) == expected, result
    assert re.search(r"status=0x0000\b", result.stderr), result

result = invoke("inequality", "x^2-2", "--variable", "x", "--relation", "lt", "--precision", "100")
assert result.returncode == 0, result
assert intervals(result.stdout.strip()) == [(Fraction(square_root.copy_negate()), Fraction(square_root), 0, 0)], result
result = invoke("inequality", "sin(x)", "--variable", "x", "--relation", "ge", "--precision", "15")
assert result.returncode == 0 and result.stdout.strip() == "unevaluated(approximate(inequality(sin(x),x,ge),15))", result
for options in [(), ("--variable", "x"), ("--relation", "gt"),
                ("--variable", "x", "--relation", "invalid"),
                ("--variable", "x", "--variable", "y", "--relation", "gt")]:
    assert invoke("inequality", "x", *options).returncode == 2

for mode, left, right, expected in [
    ("set_normalize", "interval_union(interval(1,2,1,0),interval(0,1,1,0))", None, [(0, 2, 1, 0)]),
    ("set_union", "interval(0,1,0,0)", "interval(1,2,0,0)", [(0, 1, 0, 0), (1, 2, 0, 0)]),
    ("set_intersection", "interval(0,1,1,1)", "interval(1,2,1,1)", [(1, 1, 1, 1)]),
    ("set_difference", "interval(0,1,1,1)", "interval(0,1,0,0)", [(0, 0, 1, 1), (1, 1, 1, 1)]),
    ("set_symmetric_difference", "interval(0,1,1,1)", "interval(1,2,1,1)", [(0, 1, 1, 0), (1, 2, 0, 1)]),
    ("set_complement", "interval(0,1,0,1)", None, [(negative_infinity, 0, 0, 1), (1, positive_infinity, 0, 0)]),
]:
    result = invoke(mode, left, *(("--right", right) if right is not None else ()))
    assert result.returncode == 0 and intervals(result.stdout.strip()) == expected, result
assert invoke("set_difference", "interval(0,1,1,1)").returncode == 2
result = invoke("set_normalize", "interval(x,1,1,0)")
assert result.returncode == 0 and result.stdout.strip() == "unevaluated(set_normalize(interval(x,1,1,0)))", result

interval_record = invoke("encode", "interval_union(interval(approximate(0,15),approximate(1/3,15),1,0))")
assert interval_record.returncode == 0, interval_record
nodes, root_record = graph(interval_record.stdout)
assert root_record[:2] == ["W", "1"], root_record
interval_node = nodes[int(root_record[2])]
assert interval_node[:4] == ["L", "1", "0", "2"], interval_node
assert [number_payload(nodes[int(i)])[1] for i in interval_node[4:]] == [15, 15]


def frame(text):
    return f"{len(text)}:{text}"


def document(nodes):
    return "LMCAS-GRAPH/1;" + frame(str(len(nodes))) + "".join(
        frame("".join(frame(field) for field in node)) for node in nodes) + frame(str(len(nodes) - 1))


for bad_flag in ("2", "01", "-1"):
    malformed = [list(node) for node in nodes]
    malformed[int(root_record[2])][1] = bad_flag
    rejected = invoke("decode", "-", input=document(malformed))
    assert rejected.returncode == 1 and "CorruptEncoding" in rejected.stderr, rejected
malformed = [list(node) for node in nodes]
malformed[-1][-1] = "0"
rejected = invoke("decode", "-", input=document(malformed))
assert rejected.returncode == 1, rejected

for domain, value, expected in [
    ("Z", "1/3", "disproven"), ("Q", "1/3", "proven"),
    ("Q", "approximate(1/3,15)", "proven"), ("Z", "approximate(1.1,15)", "disproven"),
    ("Q", "sqrt(2)", "disproven"), ("R", "sqrt(2)", "proven"),
    ("Q", "algebraic_root(t,0,3*t-1)", "proven"),
    ("Z", "algebraic_root(t,0,3*t-1)", "disproven"),
    ("R", "algebraic_root(t,0,t^2+1)", "disproven"),
    ("C", "algebraic_root(t,0,t^2+1)", "proven"),
    ("C", "x", "proven"), ("R", "x", "undetermined"), ("Q", "x", "undetermined"),
    ("Expr", "finite_set(x,vector(1,2))", "proven"), ("C", "vector(1,2)", "disproven"),
    ("C", "infinity(1)", "disproven"), ("Expr", "infinity(1)", "proven"),
]:
    result = invoke("set_contains", f'number_domain("{domain}")', "--right", value, "--status")
    assert result.returncode == 0 and result.stdout.strip() == expected, (domain, value, result)

for left, right, expected in [
    ('number_domain("Z")', 'number_domain("Q")', "proven"),
    ('number_domain("C")', 'number_domain("R")', "disproven"),
    ("finite_set()", 'number_domain("Q")', "proven"),
    ("finite_set(1/3,sqrt(2))", 'number_domain("Q")', "disproven"),
    ("finite_set(1,x)", 'number_domain("Q")', "undetermined"),
    ("finite_set(1,x)", 'number_domain("C")', "proven"),
]:
    result = invoke("set_subset", left, "--right", right)
    assert result.returncode == 0 and result.stdout.strip() == expected, result

for domain in ("Z", "Q", "R", "C", "Expr"):
    source = f'number_domain("{domain}")'
    encoded = invoke("encode", source)
    assert encoded.returncode == 0 and graph(encoded.stdout)[1] == ["G", domain, "0"], encoded
    decoded = invoke("decode", "-", input=encoded.stdout)
    assert decoded.returncode == 0 and decoded.stdout.strip() == source, decoded
    approximate_domain = invoke("encode", source, "--precision", "15")
    assert approximate_domain.returncode == 0 and approximate_domain.stdout == encoded.stdout, approximate_domain
    empty_domain = invoke("set_empty", source)
    assert empty_domain.returncode == 0 and empty_domain.stdout.strip() == "disproven", empty_domain
    entire = invoke("set_entire_line", source)
    assert entire.returncode == 0 and entire.stdout.strip() == ("proven" if domain == "R" else "disproven"), entire
for name in ("real", "", "Z\x00"):
    rejected = invoke("decode", "-", input=document([["G", name, "0"]]))
    assert rejected.returncode == 1 and "CorruptEncoding" in rejected.stderr, rejected
for source in ('number_domain("unknown")', 'number_domain()', 'number_domain("R",1)'):
    rejected = invoke("eval", source)
    assert rejected.returncode == 1 and "InvalidArgument" in rejected.stderr, rejected
assert invoke("set_contains", 'number_domain("Q")').returncode == 2
assert invoke("set_contains", 'number_domain("Q")', "--right", "1", "--precision", "15").returncode == 2


def parameter_guard(condition, value):
    negated = condition.startswith("!")
    predicate = condition[1:] if negated else condition
    name = predicate[:predicate.index("(")]
    assert arguments(predicate) == ["a"], condition
    truth = {
        "defined": True, "finite": True, "real": True, "extended_real": True,
        "integer": value.denominator == 1, "positive": value > 0,
        "nonnegative": value >= 0, "nonzero": value != 0,
        "negative": value < 0, "zero": value == 0,
    }[name]
    return truth != negated


for relation, compare in [
    ("gt", lambda value: value > 0), ("ge", lambda value: value >= 0),
    ("lt", lambda value: value < 0), ("le", lambda value: value <= 0),
]:
    result = invoke("parametric_inequality", "a*x^2", "--variable", "x", "--parameter", "a", "--relation", relation)
    assert result.returncode == 0 and result.stdout.startswith("interval_cases("), result
    branches = [arguments(branch) for branch in arguments(result.stdout.strip())]
    for a in map(Fraction, (-2, 0, "3/2")):
        active = [branch for branch in branches if all(parameter_guard(guard, a) for guard in branch[1:])]
        assert len(active) == 1, (a, branches)
        spans = intervals(active[0][0])
        for x in range(-2, 3):
            included = any((x > lo or (x == lo and lc)) and (x < hi or (x == hi and hc))
                           for lo, hi, lc, hc in spans)
            assert included == compare(a * x * x), (relation, a, x, spans)

result = invoke("parametric_inequality", "x+a", "--variable", "x", "--parameter", "a", "--relation", "gt")
assert result.returncode == 0 and result.stdout.startswith("interval_cases("), result
branches = [arguments(branch) for branch in arguments(result.stdout.strip())]
active = [branch for branch in branches if all(parameter_guard(guard, Fraction(3)) for guard in branch[1:])]
assert len(active) == 1, branches
specialized = invoke("set_normalize", re.sub(r"\ba\b", "3", active[0][0]))
assert specialized.returncode == 0 and intervals(specialized.stdout.strip()) == [(-3, positive_infinity, 0, 0)], specialized
linear = invoke("parametric_inequality", "a*x+1", "--variable", "x", "--parameter", "a", "--relation", "gt")
assert linear.returncode == 0 and linear.stdout.startswith("interval_cases("), linear
branches = [arguments(branch) for branch in arguments(linear.stdout.strip())]
for a in (-1, 0, 1):
    active = [branch for branch in branches if all(parameter_guard(guard, Fraction(a)) for guard in branch[1:])]
    assert len(active) == 1, (a, branches)
    specialized = invoke("set_normalize", re.sub(r"\ba\b", str(a), active[0][0]))
    assert specialized.returncode == 0, specialized
    spans = intervals(specialized.stdout.strip())
    for x in (-2, -1, 0, 1, 2):
        assert any((lo < x or (lo == x and lc)) and (x < hi or (hi == x and hc))
                   for lo, hi, lc, hc in spans) == (a*x+1 > 0), (a, x, spans)
cubic = invoke("parametric_inequality", "a*x^3+1", "--variable", "x", "--parameter", "a", "--relation", "gt")
assert cubic.returncode == 0 and cubic.stdout.startswith("interval_cases("), cubic
branches = [arguments(branch) for branch in arguments(cubic.stdout.strip())]
for a, expected in [(-1, (negative_infinity, 1)), (0, (negative_infinity, positive_infinity)),
                    (1, (-1, positive_infinity))]:
    active = []
    for branch in branches:
        guard = next(item for item in branch[1:] if "membership(" in item)
        domains = intervals(arguments(guard[guard.index("membership("):].removesuffix(")") if
                                      guard.startswith("truth(") else guard)[1])
        if any((lo < a or (lo == a and lc)) and (a < hi or (hi == a and hc))
               for lo, hi, lc, hc in domains):
            active.append(branch[0])
    assert len(active) == 1, (a, branches)
    specialized = invoke("set_normalize", re.sub(r"\ba\b", str(a), active[0]))
    assert specialized.returncode == 0 and intervals(specialized.stdout.strip()) == [(*expected, 0, 0)], specialized
unsupported = invoke("parametric_inequality", "sin(a*x)+x", "--variable", "x", "--parameter", "a", "--relation", "gt")
assert unsupported.returncode == 0 and unsupported.stdout.startswith("unevaluated(parametric_inequality("), unsupported
assert unsupported.stdout.strip().endswith(",x,gt,parameters(a)))"), unsupported


def exact_scalar(text, bindings=None):
    bindings = bindings or {}

    def evaluate(node):
        if isinstance(node, ast.Constant) and isinstance(node.value, int):
            return Fraction(node.value)
        if isinstance(node, ast.Name):
            return Fraction(bindings[node.id])
        if isinstance(node, ast.UnaryOp):
            value = evaluate(node.operand)
            return -value if isinstance(node.op, ast.USub) else value
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "rational":
            return evaluate(node.args[0]) / evaluate(node.args[1])
        assert isinstance(node, ast.BinOp), ast.dump(node)
        left, right = evaluate(node.left), evaluate(node.right)
        if isinstance(node.op, ast.Add):
            return left + right
        if isinstance(node.op, ast.Sub):
            return left - right
        if isinstance(node.op, ast.Mult):
            return left * right
        if isinstance(node.op, ast.Div):
            return left / right
        assert isinstance(node.op, ast.Pow) and right.denominator == 1
        return left ** int(right)

    return evaluate(ast.parse(text.replace("^", "**"), mode="eval").body)


def exact_matrix(text, bindings=None):
    assert text.startswith("matrix("), text
    parts = arguments(text)
    rows, columns = map(int, parts[:2])
    entries = [exact_scalar(value, bindings) for value in parts[2:]]
    assert len(entries) == rows * columns, text
    return rows, columns, entries




spectral = invoke("eigenvalues", "matrix(3,3,1,1,0,0,2,0,0,1,1)")
assert spectral.returncode == 0, spectral
assert sorted(map(exact_scalar, arguments(spectral.stdout.strip()))) == [1, 1, 2], spectral
stored_source = "matrix(2,2,approximate(1.250,3),1/3,approximate(0,100),approximate(1.250,3))"
encoded_matrix = invoke("encode", stored_source)
assert encoded_matrix.returncode == 0, encoded_matrix
nodes, stored_matrix = graph(encoded_matrix.stdout)
assert stored_matrix[:4] == ["M", "2", "2", "4"], stored_matrix
assert number_payload(nodes[int(stored_matrix[4])]) == (Decimal("1.25"), 3), nodes
assert number_payload(nodes[int(stored_matrix[6])]) == (Decimal(0), 100), nodes
assert number_payload(nodes[int(stored_matrix[7])]) == (Decimal("1.25"), 3), nodes

for command, points in [("inflection_candidates", "0"), ("inflection_points", "")]:
    result = invoke(command, "x^4", "--variable", "x")
    assert result.returncode == 0 and result.stdout.strip() == f"{command}({points})", result

implicit = invoke("implicit_differentiate", "x^2+y^2-r^2", "--variable", "x", "--variable", "y")
assert implicit.returncode == 0 and implicit.stdout.startswith("conditional("), implicit
coefficient, *premises = arguments(implicit.stdout.strip())
assert exact_scalar(coefficient, {"x": 3, "y": 4, "r": 5}) == Fraction(-3, 4)
for point, expected in [({"x": 3, "y": 4, "r": 5}, True),
                        ({"x": 0, "y": 1, "r": 2}, False),
                        ({"x": 1, "y": 0, "r": 1}, False)]:
    holds = []
    for premise in premises:
        negated = premise.startswith("!")
        predicate = premise[1:] if negated else premise
        name = predicate[:predicate.index("(")]
        value = exact_scalar(arguments(predicate)[0], point)
        truth = {"defined": True, "finite": True, "real": True, "nonzero": value != 0,
                 "positive": value > 0, "nonnegative": value >= 0}[name]
        holds.append(truth != negated)
    assert all(holds) == expected, (point, premises)
total = invoke("total_differential", "x^2+y^2", "--variable", "y", "--variable", "x", "--variable", "x")
assert total.returncode == 0 and total.stdout.startswith("vector("), total
assert [exact_scalar(value, {"x": 3, "y": 4}) for value in arguments(total.stdout.strip())] == [8, 6, 6]
empty_differential = invoke("total_differential", "x^2+y^2")
assert empty_differential.returncode == 0 and empty_differential.stdout.strip() == "vector()", empty_differential
unknown_implicit = invoke("implicit_differentiate", 'call("f",1,x)+y', "--variable", "x", "--variable", "y")
assert unknown_implicit.returncode == 0 and unknown_implicit.stdout.startswith("unevaluated(implicit_differentiate("), unknown_implicit
assert unknown_implicit.stdout.strip().endswith(",x,y))"), unknown_implicit
assert invoke("implicit_differentiate", "x+y", "--variable", "x").returncode == 2
same_variable = invoke("implicit_differentiate", "x+y", "--variable", "x", "--variable", "x")
assert same_variable.returncode == 1 and same_variable.stderr.startswith("InvalidArgument"), same_variable

preimages = invoke("preimages", "x^2", "--right", "4", "--variable", "x", "--domain", "real")
assert preimages.returncode == 0 and preimages.stdout.startswith("finite_solutions("), preimages
roots = {exact_scalar(arguments(root)[0]): int(arguments(root)[1])
         for root in arguments(preimages.stdout.strip())}
assert roots == {Fraction(-2): 1, Fraction(2): 1}, roots
for source, target, expected in [("1", "1", "all_solutions(real)"), ("1", "2", "no_solutions"),
                                 ("x^2", "-1", "no_solutions")]:
    result = invoke("preimages", source, "--right", target, "--variable", "x", "--domain", "real")
    assert result.returncode == 0 and result.stdout.strip() == expected, result
for source, target, expected in [("2*x+1", "5", Fraction(1, 2)), ("x^3", "8", Fraction(1, 12))]:
    result = invoke("inverse_derivative", source, "--right", target, "--variable", "x")
    assert result.returncode == 0 and exact_scalar(result.stdout.strip()) == expected, result
ambiguous = invoke("inverse_derivative", "x^2", "--right", "4", "--variable", "x")
assert ambiguous.returncode == 0 and ambiguous.stdout.startswith("unevaluated(inverse_derivative("), ambiguous
assert ambiguous.stdout.strip().endswith(",x,4))"), ambiguous
for source, target in [("x^3", "0"), ("1", "2")]:
    result = invoke("inverse_derivative", source, "--right", target, "--variable", "x")
    assert result.returncode == 1 and result.stderr.startswith("Domain"), result
hygienic = invoke("preimages", "x", "--right", "x", "--variable", "x", "--domain", "real")
assert hygienic.returncode == 0 and hygienic.stdout.strip() == "unevaluated(preimages(x,x,x,real))", hygienic
assert invoke("preimages", "x^2", "--variable", "x", "--domain", "real").returncode == 2
assert invoke("preimages", "x^2", "--right", "4", "--variable", "x").returncode == 2
assert invoke("inverse_derivative", "x", "--right", "1").returncode == 2

hole = invoke("simplify", "(x^2-1)/(x-1)")
assert hole.returncode == 0 and hole.stdout.startswith("conditional("), hole
reduced, *restrictions = arguments(hole.stdout.strip())
assert "/" not in reduced and exact_scalar(reduced, {"x": 2}) == 3, hole
assert any("(x-1)" in guard for guard in restrictions), hole

for source, point, expected in [
        ("sin(x)/x", "0", Fraction(1)), ("(sin(x)-x)/x^3", "0", Fraction(-1, 6)),
        ("sin(1/x)", "infinity(1)", Fraction(0)),
        ("x^10*exp(-x)", "infinity(1)", Fraction(0)),
        ("x-sqrt(x^2+x)", "infinity(1)", Fraction(-1, 2))]:
    result = invoke("limit", source, "x", point)
    assert result.returncode == 0 and exact_scalar(result.stdout.strip()) == expected, result
for source, point in [("1/x", "0"), ("sin(x)", "infinity(1)")]:
    result = invoke("limit", source, "x", point, "--status")
    assert result.returncode == 0 and result.stdout.strip() == "does_not_exist", result
    assert "status=0x0000" in result.stderr, result
for direction, sign in [("left", -1), ("right", 1)]:
    result = invoke("limit", "1/x", "x", "0", "--side", direction)
    assert result.returncode == 0 and result.stdout.strip() == f"infinity({sign})", result
unknown_limit = invoke("limit", 'call("g",1,x)', "x", "0")
assert unknown_limit.returncode == 0 and unknown_limit.stdout.startswith("unevaluated(limit("), unknown_limit
invalid_limit = invoke("limit", "ln(-x)", "x", "0", "--side", "right")
assert invalid_limit.returncode == 1 and invalid_limit.stderr.startswith("Domain"), invalid_limit
limit_source = 'limit("complex","both",x,0,sin(x)/x)'
encoded_limit = invoke("encode", limit_source)
assert encoded_limit.returncode == 0, encoded_limit
decoded_limit = invoke("decode", "-", input=encoded_limit.stdout)
assert decoded_limit.returncode == 0, decoded_limit
complex_limit = invoke("eval", decoded_limit.stdout.strip())
assert invoke("limit", "sin(x)/x", "x", "0", "--domain", "complex").stdout == complex_limit.stdout
assert complex_limit.returncode == 0 and exact_scalar(complex_limit.stdout.strip()) == 1, complex_limit


field = invoke("jacobian", "vector(x^2+y,x*y,y^3)", "--variable", "y", "--variable", "x")
assert field.returncode == 0, field
assert exact_matrix(field.stdout.strip(), {"x": 3, "y": 4}) == (3, 2, [1, 6, 3, 4, 48, 0]), field
hessian = invoke("hessian", "x^3+x*y^2", "--variable", "y", "--variable", "x", "--variable", "y")
assert hessian.returncode == 0, hessian
assert exact_matrix(hessian.stdout.strip(), {"x": 3, "y": 4}) == (3, 3, [6, 8, 6, 8, 18, 8, 6, 8, 6]), hessian
for command, source, expected in [("divergence", "vector(x^2,y^2)", 14),
                                  ("laplacian", "x^2*y^2", 50)]:
    result = invoke(command, source, "--variable", "x", "--variable", "y")
    assert result.returncode == 0 and exact_scalar(result.stdout.strip(), {"x": 3, "y": 4}) == expected, result
for source, names, expected in [("vector(-y,x)", ["x", "y"], [2]),
                                ("vector(x*y,y*z,z*x)", ["x", "y", "z"], [-4, -5, -3])]:
    result = invoke("curl", source, *(argument for name in names for argument in ("--variable", name)))
    assert result.returncode == 0 and result.stdout.startswith("vector("), result
    assert [exact_scalar(value, {"x": 3, "y": 4, "z": 5})
            for value in arguments(result.stdout.strip())] == expected, result
for order, expected in [(1, 10), (2, 2)]:
    result = invoke("directional_derivative", "x^2+y^2", "--variable", "x", "--variable", "y",
                    "--right", "vector(3,4)", "--order", str(order))
    assert result.returncode == 0 and exact_scalar(result.stdout.strip(), {"x": 3, "y": 4}) == expected, result
zero_direction = invoke("directional_derivative", "x+y", "--variable", "x", "--variable", "y",
                        "--right", "vector(0,0)")
assert zero_direction.returncode == 1 and zero_direction.stderr.startswith("Domain"), zero_direction
assert invoke("directional_derivative", "x", "--variable", "x", "--right", "vector(1)", "--order", "0").returncode == 2
assert invoke("directional_derivative", "x", "--variable", "x").returncode == 2
assert invoke("divergence", "vector(x,y)", "--variable", "x").returncode == 1
unresolved_hessian = invoke("hessian", 'call("f",1,x)', "--variable", "x")
assert unresolved_hessian.returncode == 0 and unresolved_hessian.stdout.startswith("unevaluated(matrix("), unresolved_hessian
assert "derivative(" in unresolved_hessian.stdout, unresolved_hessian

for source, point, expected in [("x^2", "1", "continuous"),
                                ("(x^2-1)/(x-1)", "1", "removable"),
                                ("sin(x)/x", "0", "removable"),
                                ("1/x", "0", "essential"),
                                ("sin(1/x)", "0", "essential"),
                                ("1/(1+exp(1/x))", "0", "jump")]:
    result = invoke("continuity_at", source, "--variable", "x", "--right", point)
    assert result.returncode == 0 and result.stdout.strip() == expected, result
unknown_continuity = invoke("continuity_at", 'call("f",1,x)', "--variable", "x", "--right", "0")
assert unknown_continuity.returncode == 0 and unknown_continuity.stdout.startswith("unevaluated(continuity_at("), unknown_continuity
assert unknown_continuity.stdout.strip().endswith(",x,0))"), unknown_continuity
assert invoke("continuity_at", "x", "--variable", "x").returncode == 2
assert invoke("continuity_at", "x", "--variable", "x", "--right", "0", "--precision", "15").returncode == 2
for source, vertical, horizontal, oblique in [
        ("1/x", [0], [0], []),
        ("(2*x+1)/(x-1)", [1], [2], []),
        ("(x^2+1)/(x-1)", [1], [], [(1, 1)]),
        ("(x^2-1)/(x-1)", [], [], [(1, 1)]),
        ("1/(1/x-1)", [1], [-1], []),
        ("sin(x)/x", [], [0], []),
        ("(x+sin(x))/x", [], [1], []),
        ("x^2", [], [], [])]:
    result = invoke("asymptotes", source, "--variable", "x")
    assert result.returncode == 0 and result.stdout.startswith("asymptotes("), result
    actual_vertical, actual_horizontal, actual_oblique = arguments(result.stdout.strip())
    assert sorted(map(exact_scalar, arguments(actual_vertical))) == vertical, result
    assert sorted(map(exact_scalar, arguments(actual_horizontal))) == horizontal, result
    lines = [tuple(map(exact_scalar, arguments(line))) for line in arguments(actual_oblique)]
    assert sorted(lines) == oblique, result
assert invoke("asymptotes", "1/x").returncode == 2

for source, expected in [
        ('relation("eq",x,0)', "undetermined"),
        ('relation("eq",x,x)', "proven"),
        ('relation("ne",x,y)', "undetermined"),
        ('relation("gt",2,1)', "proven"),
        ('relation("gt",x,0)', "undetermined"),
        ('relation("eq",approximate(0.5,15),1/2)', "proven"),
        ('relation("eq",vector(1,2),vector(1))', "disproven"),
        ('relation("eq",matrix(1,2,1,2),matrix(2,1,1,2))', "disproven"),
        ('relation("eq",finite_set(x,1),finite_set(1,x))', "proven"),
        ('logical_and(relation("eq",x,0),relation("ne",0,0))', "disproven"),
        ('logical_or(relation("eq",x,0),relation("eq",0,0))', "proven"),
        ('logical_not(relation("eq",x,0))', "undetermined"),
        ('logical_implies(relation("ne",0,0),relation("eq",x,0))', "proven"),
        ('membership(x,finite_set(y))', "undetermined"),
        ('membership(1/2,finite_set(approximate(0.5,15)))', "proven"),
        ('membership(1/2,interval(0,1,0,0))', "proven"),
        ('membership(1/2,number_domain("Z"))', "disproven")]:
    result = invoke("truth", source, "--status")
    assert result.returncode == 0 and result.stdout.strip() == expected, (source, result)
for source in ['relation("lt",complex(0,1),0)', 'logical_and(1,relation("eq",1,1))',
               'relation("eq",1,1)+1', 'sin(relation("eq",1,1))',
               'vector(relation("eq",1,1))+vector(1)',
               'approximate(relation("eq",1,1),15)']:
    result = invoke("eval", source)
    assert result.returncode == 1, (source, result)
assert invoke("truth", "1").returncode == 1
assert invoke("truth", 'relation("eq",1,1)', "--precision", "15").returncode == 2
predicate_call = invoke("eval", 'call("f",1,relation("eq",x,0))')
assert predicate_call.returncode == 0, predicate_call

for source, target, expected in [("km", "m", Fraction(1000)), ("cm", "m", Fraction(1, 100)),
                                 ("h", "min", Fraction(60)), ("g", "kg", Fraction(1, 1000))]:
    factor = invoke("unit_factor", source, "--right", target)
    assert factor.returncode == 0 and exact_scalar(factor.stdout.strip()) == expected, factor
for source, target, error in [("m", "s", "Domain"), ("unregistered", "m", "UnknownName")]:
    factor = invoke("unit_factor", source, "--right", target)
    assert factor.returncode == 1 and factor.stderr.startswith(error), factor
assert invoke("unit_factor", "km").returncode == 2
for source, expected in [
        ("vector(1,2)+vector(3,4)", [Fraction(4), Fraction(6)]),
        ("2*vector(1,2)-vector(1,1)", [Fraction(1), Fraction(3)]),
        ("matrix(2,2,1,2,3,4)*vector(5,6)", [Fraction(17), Fraction(39)])]:
    result = invoke("eval", source, "--precision", "15")
    assert result.returncode == 0 and result.stdout.startswith("vector("), result
    assert [exact_scalar(value) for value in arguments(result.stdout.strip())] == expected, result
fused_product = invoke("truth",
    'relation("eq",matrix(1,2,100000000000001,100000000000000)*'
    'matrix(2,1,approximate(1.00000000000001,15),-1),matrix(1,1,2.00000000000001))')
assert fused_product.returncode == 0 and fused_product.stdout.strip() == "proven", fused_product
local_entries = invoke("eval",
    "vector(approximate(1.2345,3),approximate(1,15))+vector(0.001,0.00000000000001)",
    "--precision", "15")
assert local_entries.returncode == 0, local_entries
assert [Fraction(value) for value in arguments(local_entries.stdout.strip())] == [
    Fraction(123, 100), Fraction(100000000000001, 100000000000000)], local_entries

for source, expected in [
        ('strip_display(convert_unit(quantity(2,"km"),"m"))', Fraction(2000)),
        ('strip_display(quantity(2,"km")+quantity(500,"m"))', Fraction(5, 2)),
        ('strip_base(quantity(2,"km")/quantity(4,"s"))', Fraction(500)),
        ('quantity(2,"km")/quantity(1,"m")', Fraction(2000)),
        ('round_result(strip_base(sqrt(quantity(9,"cm")^2)),100)', Fraction(9, 100))]:
    result = invoke("eval", source)
    assert result.returncode == 0 and Fraction(result.stdout.strip()) == expected, (source, result)
for source, expected in [
        ('relation("eq",quantity(1,"km"),quantity(1000,"m"))', "proven"),
        ('relation("eq",quantity(1,"m"),quantity(1,"s"))', "disproven"),
        ('relation("lt",quantity(1,"cm"),quantity(0.02,"m"))', "proven"),
        ('membership(quantity(1000,"m"),interval(quantity(1,"km"),quantity(1001,"m"),1,1))', "proven")]:
    result = invoke("truth", source)
    assert result.returncode == 0 and result.stdout.strip() == expected, (source, result)
for source in ['quantity(1,"m")+quantity(1,"s")', 'sin(quantity(1,"m"))',
               'convert_unit(quantity(1,"m"),"s")']:
    result = invoke("eval", source)
    assert result.returncode == 1 and result.stderr.startswith("Domain"), result
for source in ['quantity(1,"m")^approximate(2,15)', 'strip_base(1,2)']:
    assert invoke("eval", source).returncode == 1
quantity_encoded = invoke("encode", 'quantity(approximate(1/3,100),"private",1000,"distance",1)')
assert quantity_encoded.returncode == 0, quantity_encoded
quantity_nodes, quantity_root = graph(quantity_encoded.stdout)
assert quantity_root[0] == "Y" and quantity_root[1] == "private", quantity_root
coefficient = quantity_nodes[int(quantity_root[-1])]
assert number_payload(coefficient)[1] == 100
for bad_scale in ["-1", "0", "approximate(1,15)"]:
    encoded_scale = invoke("encode", bad_scale)
    assert encoded_scale.returncode == 0, encoded_scale
    _, scale_root = graph(encoded_scale.stdout)
    records = [list(node) for node in quantity_nodes]
    records[-1][2] = scale_root[1]
    frame = lambda value: f"{len(value)}:{value}"
    malformed = "LMCAS-GRAPH/1;" + frame(str(len(records)))
    malformed += "".join(frame("".join(frame(field) for field in record)) for record in records)
    malformed += frame(str(len(records) - 1))
    result = invoke("decode", malformed)
    assert result.returncode == 1 and result.stderr.startswith("CorruptEncoding"), result

for mode, left, right, extra, expected in [
        ("dot", "vector(1,2,3)", "vector(4,5,6)", [], Fraction(32)),
        ("scalar_project", "vector(3,4,5)", "vector(1,2,2)", [], Fraction(7)),
        ("mixed", "vector(1,2,3)", "vector(4,5,6)", ["--third", "vector(2,-1,4)"], Fraction(-24))]:
    result = invoke(mode, left, "--right", right, *extra, "--status")
    assert result.returncode == 0 and Fraction(result.stdout.strip()) == expected, result
for mode, expected in [("cross", [Fraction(-3), Fraction(6), Fraction(-3)]),
                       ("project", [Fraction(128, 77), Fraction(160, 77), Fraction(192, 77)])]:
    result = invoke(mode, "vector(1,2,3)", "--right", "vector(4,5,6)")
    assert result.returncode == 0 and result.stdout.startswith("vector("), result
    assert [exact_scalar(entry) for entry in arguments(result.stdout.strip())] == expected, result
for precision, exponent in [(15, 8), (100, 60)]:
    scale = 10 ** exponent
    left = f"vector(approximate({scale + 1},{precision}),{scale},0)"
    right = f"vector({scale + 2},approximate({scale + 1},{precision}),0)"
    result = invoke("cross", left, "--right", right)
    assert result.returncode == 0, result
    assert [Fraction(entry) for entry in arguments(result.stdout.strip())] == [0, 0, 1], result
projected = invoke("project", "vector(2,3)", "--right", "vector(x,1)")
assert projected.returncode == 0 and projected.stdout.startswith("conditional("), projected
unresolved = invoke("mixed", "vector(approximate(1,15)+x,0,0)",
                    "--right", "vector(0,1,0)", "--third", "vector(0,0,1)")
assert unresolved.returncode == 0 and unresolved.stdout.startswith("unevaluated(mixed("), unresolved
assert "vector(0,0,1)" in unresolved.stdout, unresolved
for arguments_ in [
        ("dot", "vector(1)"),
        ("mixed", "vector(1,2,3)", "--right", "vector(1,2,3)"),
        ("dot", "vector(1)", "--right", "vector(1)", "--third", "vector(1)")]:
    assert invoke(*arguments_).returncode == 2
invalid_projection = invoke("scalar_project", "vector(1,2)", "--right", "vector(0,0)")
assert invalid_projection.returncode == 1 and invalid_projection.stderr.startswith("Domain"), invalid_projection

for expression, expected in [
        ("round_result(asin(rational(1,3)),15)", "0.339836909454122"),
        ("round_result(acos(rational(1,3)),15)", "1.23095941734077"),
        ("acos(approximate(rational(1,3),15))", "1.23095941734078"),
        ("round_result(atan(infinity(-1)),15)", "-1.57079632679490"),
        ("approximate(asin(2),15)", "complex(1.57079632679490,1.31695789692482)"),
        ('round_result(derivative("real",x,2,asin(x)),15)', "complex(0,0.577350269189626)"),
        ('round_result(integral(x,-1,1,piecewise(x,relation("lt",x,0),2*x)),15)', "0.5"),
        ('approximate(piecewise(ln(0)+1/0,relation("eq",1,0),3),15)', "3")]:
    result = invoke("eval", expression)
    assert result.returncode == 0 and result.stdout.strip() == expected, (expression, result)
piecewise_text = 'piecewise(ln(0)+1/0,relation("eq",1,0),rational(1,3))'
piecewise_bytes = invoke("encode", piecewise_text)
assert piecewise_bytes.returncode == 0 and graph(piecewise_bytes.stdout)[1][0] == "P", piecewise_bytes
piecewise_display = invoke("decode", "-", input=piecewise_bytes.stdout)
assert piecewise_display.returncode == 0, piecewise_display
piecewise_restored = invoke("encode", piecewise_display.stdout.strip())
assert piecewise_restored.returncode == 0 and piecewise_restored.stdout == piecewise_bytes.stdout, piecewise_restored
missing_piecewise = invoke("eval", 'approximate(piecewise(1,relation("eq",1,0)),15)')
assert missing_piecewise.returncode == 1 and missing_piecewise.stderr.startswith("Domain"), missing_piecewise

for function, real, imaginary in [
        ("sin", "0.353721146918380", "0.388143263482305"),
        ("cos", "1.02156684723770", "-0.134395982699367"),
        ("exp", "1.28544416749257", "0.543477077082381"),
        ("ln", "-0.652613269015554", "0.876058050598193"),
        ("log10", "-0.283426341550298", "0.380467177201715"),
        ("sqrt", "0.653458738200219", "0.306063701207589"),
        ("asin", "0.312344253636142", "0.408851537943170"),
        ("acos", "1.25845207315876", "-0.408851537943170"),
        ("atan", "0.370420842630619", "0.370186635003395"),
        ("tan", "0.291227492938813", "0.418262465878035"),
        ("cot", "1.12115383546190", "-1.61020706910881"),
        ("sec", "0.962234411556121", "0.126590285968963"),
        ("csc", "1.28264937447730", "-1.40746946698110"),
        ("sinh", "0.312737563170643", "0.411253756129135"),
        ("cosh", "0.972706604321927", "0.132223320953245"),
        ("tanh", "0.372108676014312", "0.372211219315606"),
        ("asinh", "0.352448112886194", "0.385885964905303"),
        ("acosh", "0.408851537943170", "1.25845207315876"),
        ("atanh", "0.291246839403246", "0.415938147374226"),
        ("expm1", "0.285444167492571", "0.543477077082381"),
        ("log1p", "0.330770920572307", "0.291456794477867")]:
    result = invoke("encode", f"round_result({function}(complex(rational(1,3),rational(2,5))),15)")
    assert result.returncode == 0, result
    assert complex_payload(result.stdout) == [(Decimal(real), 15), (Decimal(imaginary), 15)], result.stdout
exact_magnitude = invoke("encode", "round_result(abs(complex(rational(5,13),rational(12,13))),200)", "--status")
assert exact_magnitude.returncode == 0, exact_magnitude
assert number_payload(graph(exact_magnitude.stdout)[1]) == (Decimal(1), 200), exact_magnitude.stdout
assert "0x0000" in exact_magnitude.stderr, exact_magnitude.stderr
for source, point, expected in [
        ("(expm1(x)-x)/x^2", "0", Fraction(1, 2)),
        ("(log1p(x)-x)/x^2", "0", Fraction(-1, 2)),
        ("tanh(x)", "infinity(-1)", Fraction(-1))]:
    result = invoke("limit", source, "x", point)
    assert result.returncode == 0 and exact_scalar(result.stdout.strip()) == expected, result
for source in ["tan(atan(infinity(1)))", "sec(atan(infinity(1)))",
               "cot(2*atan(infinity(1)))", "csc(2*atan(infinity(1)))", "atanh(1)", "log1p(-1)"]:
    result = invoke("eval", source)
    assert result.returncode == 1 and result.stderr.startswith("Domain"), result
for source, expected in [("sin(atan(infinity(1))/3)", Fraction(1, 2)),
                         ("tan(atan(infinity(1))/2)", Fraction(1)),
                         ("cot(-atan(infinity(1))/2)", Fraction(-1))]:
    result = invoke("eval", source)
    assert result.returncode == 0 and exact_scalar(result.stdout.strip()) == expected, result

for source, expected in [
        ("erf(0)", "0"), ("erfc(0)", "1"), ("gamma(2)", "1"),
        ("log_gamma(1)", "0"), ("lambert_w(-exp(-1))", "-1"),
        ("lambert_w_minus_one(-exp(-1))", "-1"),
        ("round(-5/2)", "-3"), ("round(5/2)", "3"), ("floor(-3/2)", "-2"),
        ("ceil(-3/2)", "-1"), ("sign(-1/100)", "-1"),
        ("max(-5,2,7,3)", "7"), ("min(-5,2,7,3)", "-5"),
        ("erfc(infinity(-1))", "2")]:
    result = invoke("eval", source)
    assert result.returncode == 0 and result.stdout.strip() == expected, (source, result)

for source, reference in [
        ("erf(1)", "0.842700792949714869341220635082609259296066997966302908459937897834717254096010841261983325348144888454158261532021694364852339"),
        ("beta(1/2,1/2)", "3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117067982148086513282306647093845"),
        ("lambert_w_minus_one(-1/10)", "-3.577152063957297218409391963511994880401796257793075923683527755791687236350575462861463655620846808017732465627597059470558845")]:
    for precision in (15, 100):
        result = invoke("encode", f"approximate({source},{precision})")
        assert result.returncode == 0, (source, precision, result)
        with localcontext() as context:
            context.prec = precision
            expected = +Decimal(reference)
        assert number_payload(graph(result.stdout)[1]) == (expected, precision), result.stdout

for source, expected in [
        ("approximate(log(8,2),15)", "3"),
        ("approximate(atan2(-1,1),15)", "-0.785398163397448"),
        ("approximate(atan2(-0,-1),15)", "-3.14159265358979"),
        ("approximate(atan2(infinity(1),infinity(1)),15)", "0.785398163397448"),
        ("max(approximate(1,3),approximate(2,100),-3)", "2")]:
    result = invoke("eval", source)
    assert result.returncode == 0 and Decimal(result.stdout.strip()) == Decimal(expected), (source, result)

for source, function, children in [
        ("beta(x,y)", "beta", ["x", "y"]), ("atan2(y,x)", "atan2", ["y", "x"]),
        ("log(x)", "ln", ["x"]), ("max(x,y,z)", "max", ["x", "y", "z"]),
        ("log(x,2)", "log", ["x", "N1D1:2"]),
        ("min(z,y,x)", "min", ["z", "y", "x"])]:
    result = invoke("encode", f"approximate({source},100)")
    assert result.returncode == 0, (source, result)
    nodes, root = graph(result.stdout)
    assert root[:3] == ["A", "100", "1"], root
    call = nodes[int(root[-1])]
    assert call[:3] == ["F", function, str(len(children))], call
    assert [nodes[int(index)][1] for index in call[3:]] == children, (source, nodes)
    decoded = invoke("decode", "-", input=result.stdout)
    assert decoded.returncode == 0, decoded
    restored = invoke("encode", decoded.stdout.strip())
    assert restored.returncode == 0 and restored.stdout == result.stdout, restored

negative_gamma = invoke("eval", "approximate(gamma(-1/2),100)")
assert negative_gamma.returncode == 0 and negative_gamma.stdout.startswith("-3.54490770181103205459"), negative_gamma
for source, prefix in [("si(1)", "0.9460830703671830149413533"), ("si(2)", "1.60541297680269484857672"),
                       ("zeta(3)", "1.202056903159594285399738"), ("elliptic_e(-1)", "1.910098894513856008952381"),
                       ("elliptic_k(1/2)", "1.85407467730137191843385")]:
    result = invoke("eval", source, "--precision", "25")
    assert result.returncode == 0 and result.stdout.startswith(prefix), (source, result)
for source, prefix in [("ei(2)", "4.954234356001890163379505"), ("E1(2)", "0.0489005107080611195672398352"),
                       ("ci(2)", "0.42298082877486499569856515"), ("li(2)", "1.04516378011749278484458888")]:
    result = invoke("eval", f"approximate({source},100)")
    assert result.returncode == 0 and result.stdout.startswith(prefix), (source, result)
for source, real, imag in [("si(complex(1,1))", "1.10422265823558", "0.882453805007918"),
                           ("erf(complex(1,1))", "1.31615128169795", "0.190453469237835"),
                           ("E1(-1)", "-1.89511781635594", "-3.14159265358979")]:
    result = invoke("encode", f"approximate({source},15)")
    assert result.returncode == 0 and complex_payload(result.stdout) == [(Decimal(real), 15), (Decimal(imag), 15)], result

for source in ["beta(1)", "beta(1,2,3)", "atan2(1)", "atan2(1,2,3)", "log()", "log2(x,y)",
               "log(2,3,4)", "max()", "min()", "erf(1,2)", "lambert_w_minus_one()"]:
    result = invoke("eval", source)
    assert result.returncode == 1 and result.stderr.startswith("InvalidArgument"), (source, result)
for source in ["gamma(0)", "digamma(-1)", "beta(2,0)", "ei(0)", "E1(0)", "li(1)",
               "elliptic_k(1)", "zeta(1)",
               "log(2,1)", "atan2(0,0)", "atan2(-0,0)", "max(1,complex(0,1))"]:
    result = invoke("eval", source)
    assert result.returncode == 1 and result.stderr.startswith("Domain"), (source, result)

for source, function in [("exp(-x^2)", "erf"), ("exp(x)/x", "ei"),
                         ("sin(x)/x", "si"), ("cos(x)/x", "ci"), ("1/ln(x)", "li")]:
    primitive = invoke("integrate", source, "x", "--status")
    assert primitive.returncode == 0 and primitive.stdout.startswith("conditional("), (source, primitive)
    body, *conditions = arguments(primitive.stdout.strip())
    assert f"{function}(" in body and "real(x)" in conditions, primitive
    slope = invoke("diff", body, "x", "--at", "2", "--precision", "15")
    expected = invoke("eval", re.sub(r"\bx\b", "(2)", source), "--precision", "15")
    assert slope.returncode == expected.returncode == 0, (source, slope, expected)
    assert Decimal(slope.stdout.strip()) == Decimal(expected.stdout.strip()), (source, slope, expected)

for source in ["exp(x^2)", "digamma(x)", "x+sin(x^3)", "complex(0,1)"]:
    result = invoke("integrate", source, "x")
    assert result.returncode == 0, (source, result)
    value, *_ = arguments(result.stdout.strip())
    slope = invoke("diff", value, "x", "--at", "2", "--precision", "15")
    expected = invoke("eval", re.sub(r"\bx\b", "(2)", source), "--precision", "15")
    assert slope.returncode == expected.returncode == 0, (source, slope, expected)
    if source == "complex(0,1)":
        assert slope.stdout.strip() == expected.stdout.strip(), (slope, expected)
    else:
        assert Decimal(slope.stdout.strip()) == Decimal(expected.stdout.strip()), (source, slope, expected)
scoped_primitive = invoke("integrate", "t+sin(t^3)", "t", "--at", "y")
assert scoped_primitive.returncode == 0 and scoped_primitive.stdout.startswith("unevaluated("), scoped_primitive
scoped_value, *_ = arguments(scoped_primitive.stdout.strip())
scoped_slope = invoke("diff", scoped_value, "y", "--at", "2", "--precision", "15")
scoped_expected = invoke("eval", "2+sin(8)", "--precision", "15")
assert scoped_slope.returncode == scoped_expected.returncode == 0, (scoped_slope, scoped_expected)
assert Decimal(scoped_slope.stdout.strip()) == Decimal(scoped_expected.stdout.strip()), (scoped_slope, scoped_expected)
scoped_encoded = invoke("encode", scoped_value)
assert scoped_encoded.returncode == 0, scoped_encoded
scoped_decoded = invoke("decode", "-", input=scoped_encoded.stdout)
assert scoped_decoded.returncode == 0, scoped_decoded
assert invoke("encode", scoped_decoded.stdout.strip()).stdout == scoped_encoded.stdout
complex_primitive = invoke("integrate", "complex(0,1)", "t", "--domain", "complex", "--at", "complex(0,1)")
assert complex_primitive.returncode == 0 and complex_primitive.stdout.strip() == "-1", complex_primitive
for options in [(), ("x", "y"), ("x", "--right", "1")]:
    assert invoke("integrate", "x", *options).returncode == 2
primitive_input = invoke("integrate", "-", "x", input=" " * (1_048_576 + 1) + "x")
assert primitive_input.returncode == 0, primitive_input
primitive_reference = invoke("integrate", "x", "x")
assert primitive_reference.returncode == 0, primitive_reference
assert primitive_input.stdout == primitive_reference.stdout, primitive_input

periodic_roots = invoke("solve", "sin(2*x)-1/2", "x")
assert periodic_roots.returncode == 0, periodic_roots
families = periodic_roots.stdout.strip().split(" U ")
assert len(families) == 2, periodic_roots
for family in families:
    assert family.startswith("{") and family.endswith(" in Z}"), family
    value, name = family[1:-6].split(" | ")
    for k in [-2, 0, 1]:
        point = re.sub(rf"\b{re.escape(name)}\b", f"({k})", value)
        residual = invoke("eval", f"sin(2*({point}))-1/2")
        assert residual.returncode == 0 and residual.stdout.strip() == "0", (periodic_roots, residual)
for source in ["exp(2*x)", "exp(2*x)+exp(x)+1", "ln(x)/(x-1)"]:
    result = invoke("solve", source, "x")
    assert result.returncode == 0 and result.stdout.strip() == "{}", (source, result)
quadratic_phase = invoke("solve", "sin(x^2)", "x")
assert quadratic_phase.returncode == 0 and quadratic_phase.stdout.count(" in Z") == 2, quadratic_phase
preimage = invoke("solve", "sin(x^3)", "x")
assert preimage.returncode == 0 and preimage.stdout.startswith("{x in R | ") and "sin(" in preimage.stdout, preimage
substitution = invoke("substitution_polynomial", "exp(2*x)+exp(x)+1", "--variable", "x")
assert substitution.returncode == 0, substitution
u, atom, polynomial = arguments(substitution.stdout.strip())
for value in [-1, 0, 2]:
    restored = re.sub(rf"\b{re.escape(u)}\b", f"({value})", polynomial)
    result = invoke("eval", restored)
    assert result.returncode == 0 and int(result.stdout.strip()) == value * value + value + 1, result
factorization = invoke("factor_transcendental", "sin(x)^2-x^2", "--variable", "x")
assert factorization.returncode == 0, factorization
reconstructed = "*".join(f"({factor})" for factor in arguments(factorization.stdout.strip()))
factor_residual = invoke("expand", f"({reconstructed})-(sin(x)^2-x^2)")
assert factor_residual.returncode == 0 and factor_residual.stdout.strip() == "0", factor_residual
for command in ["solve", "factor_transcendental", "substitution_polynomial"]:
    assert invoke(command, "sin(x)").returncode == 2
    assert invoke(command, "sin(x)", "--variable", "x", "--precision", "15").returncode == 2

bounded_options = ["--variable", "x", "--precision", "30", "--lower", "-2", "--upper", "2",
                   "--min-width", "1/100", "--max-depth", "16"]
refinement_options = ["--ftol", "1e-20", "--step-atol", "1e-20", "--step-rtol", "0",
                      "--min-derivative", "0", "--max-iterations", "100"]
isolated = invoke("isolate_roots", "x^3-x", *bounded_options)
assert isolated.returncode == 0 and isolated.stdout.startswith("root_isolation(complete,"), isolated
bounded = invoke("search_roots", "x^3-x", *bounded_options, *refinement_options)
assert bounded.returncode == 0, bounded
status, *roots = arguments(bounded.stdout.strip())
assert status == "complete" and len(roots) == 3, bounded
assert sorted(Decimal(arguments(root)[0]) for root in roots) == [Decimal(-1), Decimal(0), Decimal(1)], bounded
capped = invoke("search_roots", "x^3-x", *bounded_options, *refinement_options, "--max-roots", "1")
assert capped.returncode == 0 and capped.stdout.startswith("bounded_roots(incomplete,"), capped
assert "interval(" in capped.stdout, capped
for command in ["isolate_roots", "search_roots"]:
    assert invoke(command, "x", "--variable", "x").returncode == 2

fourier = invoke("fft", "vector(0,1,0,0)", "--precision", "40", "--algorithm", "radix4")
assert fourier.returncode == 0, fourier
components = [tuple(Decimal(value) for value in arguments(entry))
              for entry in arguments(fourier.stdout.strip())]
assert components == [(1, 0), (0, -1), (-1, 0), (0, 1)], fourier
inverse = invoke("inverse_fft", fourier.stdout.strip(), "--precision", "40")
assert inverse.returncode == 0, inverse
assert [tuple(Decimal(value) for value in arguments(entry))
        for entry in arguments(inverse.stdout.strip())] == [(0, 0), (1, 0), (0, 0), (0, 0)], inverse
prime_fft = invoke("fft", "vector(1,2,3)", "--precision", "40")
assert prime_fft.returncode == 0, prime_fft
with localcontext() as context:
    context.prec = 50
    expected = [(Decimal(6), Decimal(0)), (Decimal("-1.5"), Decimal(3).sqrt() / 2),
                (Decimal("-1.5"), -Decimal(3).sqrt() / 2)]
    actual = [tuple(Decimal(value) for value in arguments(entry))
              for entry in arguments(prime_fft.stdout.strip())]
    assert len(actual) == len(expected) and all(abs(a - b) < Decimal("1e-35")
        for pair, target in zip(actual, expected) for a, b in zip(pair, target)), prime_fft
padded = invoke("fft_pad", "vector(1,2,3)", "--precision", "40")
assert padded.returncode == 0, padded
assert [tuple(Decimal(value) for value in arguments(entry))
        for entry in arguments(padded.stdout.strip())] == [(1, 0), (2, 0), (3, 0), (0, 0)], padded

for method, nodes, values, queries, controls, expected in [
    ("linear", "0,1,2", "0,1,4", "1/2,3/2", [], [".5", "2.5"]),
    ("lagrange", "2,0,1", "4,0,1", "1/2,3/2", [], [".25", "2.25"]),
    ("spline", "0,1,2", "0,1,4", "1/2,3/2", [], [".3125", "2.3125"]),
    ("spline", "0,1,2", "0,1,4", "1/2,3/2",
     ["--boundary", "clamped", "--derivative-left", "0", "--derivative-right", "4"], [".25", "2.25"]),
    ("spline", "0,1,2,3", "0,1,8,27", "1/2,3/2",
     ["--boundary", "not_a_knot"], [".125", "3.375"]),
    ("spline", "0,1,2,3", "0,1,-1,0", "1/2,3/2,5/2",
     ["--boundary", "periodic", "--periodic-tolerance", "0"], [".875", "0", "-.875"]),
    ("pchip", "0,1,2", "0,1,4", "1/2,3/2", [], [".3125", "2.1875"]),
    ("akima", "0,1,2,3,4", "0,1,4,9,16", "1/2,3/2",
     ["--akima-tolerance", "0"], [".25", "2.25"]),
]:
    result = invoke("interpolate", f"vector({values})", "--nodes", f"vector({nodes})",
                    "--query", f"vector({queries})", "--method", method, "--precision", "40", *controls)
    assert result.returncode == 0, (method, controls, result)
    actual = [Decimal(value) for value in arguments(result.stdout.strip())]
    assert len(actual) == len(expected) and all(abs(a - Decimal(b)) < Decimal("1e-35")
        for a, b in zip(actual, expected)), (method, controls, result)
for method, nodes_x, nodes_y, values, expected in [
    ("bilinear", "0,2", "0,4", "matrix(2,2,0,8,2,10)", "2.5"),
    ("bicubic", "0,1,3,4", "-1,0,2,5", "matrix(4,4,2,0,8,50,3,1,9,51,29,27,35,77,66,64,72,114)", "2.125"),
]:
    result = invoke("interpolate_grid", values, "--x-nodes", f"vector({nodes_x})",
                    "--y-nodes", f"vector({nodes_y})", "--query-x", "vector(1/2)", "--query-y", "vector(1)",
                    "--method", method, "--precision", "40")
    assert result.returncode == 0, result
    value, = arguments(result.stdout.strip())
    assert abs(Decimal(value) - Decimal(expected)) < Decimal("1e-35"), result
for command in ["fft", "inverse_fft", "fft_pad", "interpolate", "interpolate_grid"]:
    assert invoke(command, "vector(1,2)").returncode == 2
assert invoke("fft", "vector(1,2,3)", "--precision", "40", "--algorithm", "radix4").returncode == 1
assert invoke("interpolate", "vector(0,1)", "--nodes", "vector(0,1)", "--query", "vector(2)",
              "--method", "linear", "--precision", "40").returncode == 1

system_options = ["--variable", "x", "--variable", "y", "--precision", "60",
                  "--initial", "vector(0,0)", "--absolute-tolerance", "1e-50",
                  "--relative-tolerance", "0", "--max-iterations", "1"]
for command, jacobian in [
        ("newton_system", []),
        ("newton_system", ["--jacobian", "matrix(2,2,2,1,1,-1)"]),
        ("broyden", [])]:
    solved = invoke(command, "vector(2*x+y-4,x-y+1)", *system_options, *jacobian)
    assert solved.returncode == 0, solved
    stop, state, residual, gradient, objective, iterations, *_ = arguments(solved.stdout.strip())
    assert stop == "converged" and int(iterations) == 1, solved
    assert [Decimal(value) for value in arguments(state)] == [Decimal(1), Decimal(2)], solved
    assert Decimal(residual) == 0 and gradient == objective == "none", solved

for precision, tolerance in [(15, "1e-10"), (100, "1e-90")]:
    solved = invoke("newton_system", "vector(x^2-2)", "--variable", "x",
                    "--precision", str(precision), "--initial", "vector(1)",
                    "--absolute-tolerance", tolerance, "--relative-tolerance", "0",
                    "--max-iterations", "20", "--jacobian", "matrix(1,1,2*x)")
    assert solved.returncode == 0, solved
    stop, state, residual, *_ = arguments(solved.stdout.strip())
    actual = Decimal(arguments(state)[0])
    with localcontext() as reference:
        reference.prec = 220
        assert stop == "converged" and abs(actual - Decimal(2).sqrt()) <= Decimal(tolerance), solved
        assert abs(actual * actual - 2) <= Decimal(tolerance), solved
        assert 0 <= Decimal(residual) <= Decimal(tolerance), solved

optimization_options = ["--variable", "x", "--precision", "60", "--initial", "vector(0)",
                        "--absolute-tolerance", "1e-50", "--relative-tolerance", "0",
                        "--max-iterations", "1", "--max-trials", "50"]
for command, history in [("lbfgs", ["--history", "4"]), ("gradient_descent", [])]:
    minimum = invoke(command, "(x-3)^2", *optimization_options,
                     "--gradient", "vector(2*(x-3))", *history)
    assert minimum.returncode == 0, minimum
    stop, state, residual, _, objective, iterations, *_ = arguments(minimum.stdout.strip())
    assert stop == "converged" and int(iterations) == 1, minimum
    assert Decimal(arguments(state)[0]) == 3 and Decimal(residual) == Decimal(objective) == 0, minimum

for jacobian in [[], ["--jacobian", "matrix(1,1,2*x)"]]:
    stationary = invoke("levenberg_marquardt", "vector(x^2+1)", "--variable", "x",
                        "--precision", "60", "--initial", "vector(0.5)",
                        "--absolute-tolerance", "1e-50", "--relative-tolerance", "0",
                        "--max-iterations", "1", "--max-trials", "20", "--damping", "1.5", *jacobian)
    assert stationary.returncode == 0, stationary
    stop, state, residual, gradient, _, iterations, *_ = arguments(stationary.stdout.strip())
    assert stop == "converged" and int(iterations) == 1, stationary
    assert Decimal(arguments(state)[0]) == 0 and Decimal(residual) == 1 and Decimal(gradient) == 0, stationary

fit = ["levenberg_marquardt", "vector(x-1,x-3)", "--variable", "x", "--precision", "40", "--initial", "vector(0)",
       "--absolute-tolerance", "1e-20", "--relative-tolerance", "0", "--max-iterations", "50",
       "--max-trials", "30", "--damping", "0.001"]
for jacobian in [[], ["--jacobian", "matrix(2,1,1,1)"]]:
    for bounds, point, cost in [([], 2, 1), (["--lower", "vector(0)", "--upper", "vector(1)"], 1, 2)]:
        result = invoke(*fit, *jacobian, *bounds)
        assert result.returncode == 0, result
        stop, state, residual, gradient, objective, *_ = arguments(result.stdout.strip())
        assert stop == "converged" and Decimal(gradient) <= Decimal("1e-20"), result
        assert abs(Decimal(arguments(state)[0]) - point) <= Decimal("1e-20"), result
        assert abs(Decimal(objective) - cost) <= Decimal("1e-20"), result
        if not bounds:
            assert "residual_count(2)" in result.stdout and "step_rank(1)" in result.stdout, result
assert invoke(*fit, "--jacobian", "matrix(1,2,1,1)").returncode != 0

short_step = invoke("numeric_root", "x^2-2", "--variable", "x", "--precision", "30", "--method", "newton",
                    "--initial", "1", "--derivative", "2*x", "--ftol", "0", "--step-atol", "1",
                    "--step-rtol", "0", "--min-derivative", "0", "--max-iterations", "1")
assert short_step.returncode == 0 and "step_tolerance" in short_step.stdout and "converged=false" in short_step.stdout, short_step
quadratic = invoke("quadrature", "x^2", "--variable", "x", "--precision", "30", "--method", "adaptive_simpson",
                   "--lower", "0", "--upper", "1", "--atol", "1e-8", "--rtol", "0", "--max-depth", "4",
                   "--max-evaluations", "100")
assert quadratic.returncode == 0 and "error_kind=estimated" in quadratic.stdout and "0.333333333333333" in quadratic.stdout, quadratic

least_squares = invoke("sparse_solve", "matrix(3,2,1,0,0,1,1,1)", "--method", "qr", "--right", "vector(1,2,6)")
assert least_squares.returncode == 0 and least_squares.stdout.strip() == "vector(2,3)", least_squares
singular_matrix = "matrix(2,2,1,2,2,4)"
rank = invoke("sparse_rank", singular_matrix)
assert rank.returncode == 0 and rank.stdout.strip() == "1", rank
solution = invoke("sparse_solve", singular_matrix, "--method", "qr", "--right", "vector(5,10)")
assert solution.returncode == 0 and solution.stdout.strip() == "vector(1,2)", solution
spectrum = [singular_matrix, "--precision", "40", "--maximum-sweeps", "20"]
svd = invoke("sparse_svd", *spectrum)
assert svd.returncode == 0, svd
singular_values = arguments(svd.stdout.strip())[1].removeprefix("singular_values=")
assert list(map(Decimal, arguments(singular_values))) == [5, 0], svd
diagnostic = invoke("sparse_diagnostics", *spectrum, "--tolerance", "1e-25")
assert diagnostic.returncode == 0 and "rank=1," in diagnostic.stdout and "condition=infinity(1)" in diagnostic.stdout, diagnostic
for command in ("sparse_iterative", "sparse_operator"):
    for method in ("lsmr", "lsqr"):
        fit_result = invoke(command, "matrix(3,2,1,2,2,4,0,0)", "--method", method, "--right", "vector(3,6,1)",
                            "--absolute-tolerance", "1e-25", "--relative-tolerance", "1e-25", "--precision", "40")
        assert fit_result.returncode == 0, fit_result
        metrics = dict(field.split("=", 1) for field in arguments(fit_result.stdout.strip()))
        assert metrics["termination"] == "stationary" and metrics["converged"] == "true", fit_result
        assert abs(Decimal(metrics["final_residual"]) - 1) < Decimal("1e-25"), fit_result
        assert Decimal(metrics["normal_residual"]) < Decimal("1e-25"), fit_result
        assert Decimal(metrics["condition_estimate"]) >= Decimal("0.99999"), fit_result
        a, b = map(Decimal, arguments(metrics["solution"]))
        assert abs(a * 5 - 3) + abs(b * 5 - 6) < Decimal("1e-25"), fit_result
tensor = invoke("tensor_from_flat", "vector(1,2,3,4,5,6,7,8)", "--shape", "vector(2,2,2)")
assert tensor.returncode == 0, tensor
total = invoke("tensor_sum_axis", tensor.stdout.strip(), "--axes", "vector(2,0,1)")
assert total.returncode == 0 and total.stdout.strip() == "36", total
kept = invoke("tensor_sum_axis", tensor.stdout.strip(), "--axes", "vector(2,0)", "--keepdims", "true")
assert kept.returncode == 0 and invoke("tensor_shape", kept.stdout.strip()).stdout.strip() == "vector(1,2,1)", kept

flat = invoke("tensor_from_flat", "vector(1,2,3,4,5,6,7,8,9,10,11,12)", "--shape", "vector(2,2,3)")
literal = "tensor(vector(2,2,3),1,2,3,4,5,6,7,8,9,10,11,12)"
assert flat.returncode == 0 and flat.stdout.strip() == literal, flat
for command, options, expected in [
    ("tensor_norm", [], "(5*sqrt(26))"),
    ("tensor_sum_axis", ["--axes", "vector(0,2)", "--keepdims", "false"], "tensor(vector(2),30,48)"),
]:
    piped = invoke(command, "-", *options, input=flat.stdout)
    direct = invoke(command, literal, *options)
    assert piped.returncode == direct.returncode == 0 and piped.stdout == direct.stdout, (piped, direct)
    assert piped.stdout.strip() == expected, piped
for args in [
    ("tensor_from_flat", "vector(1,2)", "--shape", "vector(2,2)"),
    ("tensor_sum_axis", literal, "--axes", "vector(0,0)"),
    ("tensor_sum_axis", literal, "--axis", "3"),
    ("tensor_sum_axis", literal, "--axis", "0", "--keepdims", "1"),
]:
    rejected = invoke(*args)
    assert rejected.returncode == 1 and not rejected.stdout and rejected.stderr.startswith("InvalidArgument"), rejected

stopping_options = ["--variable", "x", "--precision", "30", "--initial", "vector(1)",
                    "--absolute-tolerance", "0", "--relative-tolerance", "0", "--max-iterations", "1"]
limited = invoke("newton_system", "vector(x^2-2)", *stopping_options, "--jacobian", "matrix(1,1,2*x)")
assert limited.returncode == 0, limited
stop, state, residual, _, _, iterations, *_ = arguments(limited.stdout.strip())
assert stop == "iteration_limit" and int(iterations) == 1, limited
assert Decimal(arguments(state)[0]) == Decimal("1.5") and Decimal(residual) == Decimal("0.25"), limited
singular = invoke("newton_system", "vector(1)", *stopping_options, "--jacobian", "matrix(1,1,0)")
assert singular.returncode == 0, singular
stop, state, residual, _, _, iterations, *_ = arguments(singular.stdout.strip())
assert stop == "singular_jacobian" and int(iterations) == 0, singular
assert Decimal(arguments(state)[0]) == Decimal(residual) == 1, singular
rejected = invoke("gradient_descent", "100000000*(x-3)^2", "--variable", "x", "--precision", "30",
                  "--initial", "vector(0)", "--absolute-tolerance", "0", "--relative-tolerance", "0",
                  "--max-iterations", "1", "--max-trials", "2", "--gradient", "vector(200000000*(x-3))")
assert rejected.returncode == 0, rejected
stop, state, residual, _, objective, iterations, *_ = arguments(rejected.stdout.strip())
assert stop == "line_search_failed" and int(iterations) == 0, rejected
assert Decimal(arguments(state)[0]) == 0 and Decimal(residual) == 600000000 and Decimal(objective) == 900000000, rejected
for command in ["newton_system", "broyden", "lbfgs", "levenberg_marquardt", "gradient_descent"]:
    assert invoke(command, "vector(x)", "--variable", "x").returncode == 2
assert invoke("newton_system", "vector(x,1)", *stopping_options).returncode != 0
assert invoke("gradient_descent", "(x-3)^2", *optimization_options, "--gradient", "vector(1,2)").returncode != 0

# Statistics retain exact observations through cancellation and bin selection.
for precision in [15, 100]:
    with localcontext() as context:
        context.prec = 150
        tolerance = Decimal("1e-13") if precision == 15 else Decimal("1e-90")
        for method, expected in [
            ("mean", Decimal(2)), ("variance_population", Decimal(2) / 3),
            ("variance_sample", Decimal(1)), ("stddev_population", (Decimal(2) / 3).sqrt()),
            ("stddev_sample", Decimal(1)), ("median", Decimal(2)),
        ]:
            result = invoke("statistics", "vector(1,2,3)", "--method", method, "--precision", str(precision))
            assert result.returncode == 0 and abs(Decimal(result.stdout) - expected) < tolerance, result
        result = invoke("statistics", "vector(1e1000/3,1,-(1e1000+1)/3)",
                        "--method", "mean", "--precision", str(precision))
        assert result.returncode == 0 and abs(Decimal(result.stdout) - Decimal(2) / 9) < tolerance, result
        for method, expected in [
            ("covariance_population", Decimal(4) / 3), ("covariance_sample", Decimal(2)),
            ("correlation_population", Decimal(1)), ("correlation_sample", Decimal(1)),
        ]:
            result = invoke("statistics", "vector(1,2,3)", "--method", method,
                            "--paired", "vector(3,5,7)", "--precision", str(precision))
            assert result.returncode == 0 and abs(Decimal(result.stdout) - expected) < tolerance, result
        result = invoke("statistics", "vector(1,2,3)", "--method", "quantile",
                        "--probability", "1/4", "--precision", str(precision))
        assert result.returncode == 0 and Decimal(result.stdout) == Decimal("1.5"), result
        histogram = invoke("histogram", "vector(0,1/3,2/3,1)", "--bins", "3", "--precision", str(precision))
        assert histogram.returncode == 0, histogram
        edges, counts = arguments(histogram.stdout.strip())
        assert [int(x) for x in arguments(counts)] == [1, 1, 2], histogram
        for actual, expected in zip(arguments(edges), [Decimal(0), Decimal(1) / 3, Decimal(2) / 3, Decimal(1)]):
            assert abs(Decimal(actual) - expected) < tolerance, histogram
        covariance = invoke("statistics_matrix", "matrix(3,2,1,3,2,5,3,7)",
                            "--method", "covariance_sample", "--precision", str(precision))
        assert covariance.returncode == 0, covariance
        assert [Decimal(x) for x in arguments(covariance.stdout.strip())[2:]] == [1, 2, 2, 4], covariance
        for family, parameters, x, expected_density, expected_cdf, probability, expected_quantile in [
            ("student_t", "vector(1)", "1", None, Decimal("0.75"), "0.75", Decimal(1)),
            ("chi_squared", "vector(2)", "2", (-Decimal(1)).exp() / 2, 1 - (-Decimal(1)).exp(), "0.5", 2 * Decimal(2).ln()),
            ("f", "vector(2,2)", "1", Decimal("0.25"), Decimal("0.5"), "0.5", Decimal(1)),
            ("gamma", "vector(1,2)", "2", (-Decimal(1)).exp() / 2, 1 - (-Decimal(1)).exp(), "0.5", 2 * Decimal(2).ln()),
            ("beta", "vector(2,3)", "0.5", Decimal("1.5"), Decimal(11) / 16, "11/16", Decimal("0.5")),
            ("normal", "vector(0,1)", "0", None, Decimal("0.5"), "0.5", Decimal(0)),
        ]:
            for operation, argument, expected in [
                ("density", x, expected_density), ("cdf", x, expected_cdf), ("quantile", probability, expected_quantile)
            ]:
                if expected is None:
                    continue
                options = ["--max-iterations", "100000"] if operation != "density" else []
                result = invoke("distribution", parameters, "--family", family, "--operation", operation,
                                "--argument", argument, "--precision", str(precision), *options)
                assert result.returncode == 0 and abs(Decimal(result.stdout) - expected) < tolerance, result
        for family, parameters, extra, density, cumulative in [
            ("binomial", "vector(1/2)", ["--trials", "10"], Decimal(15) / 128, Decimal(11) / 64),
            ("poisson", "vector(2)", [], Decimal(4) / 3 * (-Decimal(2)).exp(), Decimal(19) / 3 * (-Decimal(2)).exp()),
        ]:
            for operation, expected in [("density", density), ("cdf", cumulative)]:
                options = ["--max-iterations", "100000"] if operation == "cdf" else []
                result = invoke("distribution", parameters, "--family", family, "--operation", operation,
                                "--count", "3", "--precision", str(precision), *extra, *options)
                assert result.returncode == 0 and abs(Decimal(result.stdout) - expected) < tolerance, result

with localcontext() as context:
    context.prec = 120
    tail = Decimal("13.310921371425170890029500956701224977746340014600232139935569852791696386852689140251720330501400319527566389")
    for precision in (80, 100):
        for probability, expected in [("1e-40", -tail), ("1-1e-40", tail)]:
            result = invoke("distribution", "vector(0,1)", "--family", "normal", "--operation", "quantile",
                            "--argument", probability, "--precision", str(precision), "--max-iterations", "1000")
            assert result.returncode == 0, result
            assert abs(Decimal(result.stdout) - expected) <= Decimal(10) ** (2 - precision), result

for command in ["statistics", "statistics_matrix", "histogram", "distribution"]:
    assert invoke(command, "vector(1,2,3)").returncode == 2
assert invoke("statistics", "vector(1)", "--method", "variance_sample", "--precision", "15").returncode != 0
assert invoke("statistics", "vector(1,2)", "--method", "quantile", "--probability", "2", "--precision", "15").returncode != 0
assert invoke("distribution", "vector(0,1)", "--family", "normal", "--operation", "cdf",
              "--argument", "0", "--precision", "100").returncode != 0

# Independent 260-digit references for the documented midpoint stream and samplers.
random_seed = str(0x0123456789ABCDEF)
random_cases = [
    ("normal", "vector(1/3,7/5)", "-1.29202622807208",
     "-0.4286438523044589072611563467728412690242366988507841938712877288892117582562327590454546566826246622"),
    ("exponential", "vector(7/5)", "1.25396629311263",
     "1.253966293112625492996347940089707076892534333439118362868195092316533731921720062600638424799283069"),
    ("gamma", "vector(2/3,7/5)", "0.372757230278806",
     "1.084876930942620369917310908373222617599554674895159360433493838860052231434516998766320610960574868"),
    ("beta", "vector(2/3,7/5)", "0.0818173597700991",
     "0.3365350387551719923709105647878835052080243299688792872623455953797128174325480796998109757565822773"),
    ("chi_squared", "vector(7/5)", "0.566340297402088",
     "1.601774615969599374216433803965942469436812788341775006385288766146195421671947812563383551789051717"),
    ("student_t", "vector(7/5)", "-2.41841194086287",
     "-0.3624359790276044562659941653390550746578338390835185803353736369523161927258380843072132279309183663"),
    ("f", "vector(2/3,7/5)", "0.1149676986917",
     "0.6873187179843827990200388013021025120539765135104227059064023005698204742405697668659262767132889215"),
]
for precision in [15, 100]:
    for family, parameters, p15, p100 in random_cases:
        result = invoke("random", parameters, "--family", family, "--seed", random_seed,
                        "--precision", str(precision))
        assert result.returncode == 0 and Decimal(result.stdout) == Decimal(p15 if precision == 15 else p100), result
    for family, parameters, options, expected in [
        ("poisson", "vector(2.5)", [], "1"),
        ("binomial", "vector(0.3)", ["--trials", "8"], "1"),
        ("uniform", "vector(0,1)", [], "0.635782487742136" if precision == 15 else
         "0.6357824877421369180515244456957539702296080209983865059300587796811354191344996187803666949619772998"),
    ]:
        result = invoke("random", parameters, "--family", family, "--seed", random_seed,
                        "--precision", str(precision), *options)
        assert result.returncode == 0 and Decimal(result.stdout) == Decimal(expected), result
    result = invoke("random_vector", "vector(0,1)", "--count", "1", "--seed", random_seed,
                    "--precision", str(precision))
    assert result.returncode == 0 and Decimal(result.stdout.strip()[7:-1]) == Decimal(expected), result
words = [0xA2C2A42038D4EC3D, 0x05FC25D0738E7B0F, 0x625E7BFF938E701E, 0x1BA4DDC6FE2B5726]
result = invoke("random_words", "vector()", "--count", "4", "--seed", random_seed)
assert result.returncode == 0 and result.stdout.strip() == "vector(" + ",".join(map(str, words)) + ")", result
for option, expected in [("--jump", 0xA6C7C7BC2F6F5F50), ("--long-jump", 0x72D1EE527E23C070)]:
    result = invoke("random_words", "vector()", "--count", "1", "--seed", random_seed, option, "1")
    assert result.returncode == 0 and result.stdout.strip() == f"vector({expected})", result
result = invoke("random_shuffle", "vector(0,1,2,3,4)", "--seed", random_seed)
assert result.returncode == 0 and result.stdout.strip() == "vector(1,0,4,3,2)", result
result = invoke("random_choice", "vector(0,1,2,3,4)", "--seed", random_seed)
assert result.returncode == 0 and result.stdout.strip() == "2", result
result = invoke("random_integer", "vector()", "--lower", str(-(1 << 63)), "--upper", str((1 << 63) - 1),
                "--seed", random_seed)
assert result.returncode == 0 and int(result.stdout) == words[0] - (1 << 63), result
assert invoke("random", "vector(0,1)", "--family", "normal", "--seed", random_seed).returncode == 2
assert invoke("random", "vector(0,1)", "--family", "normal", "--precision", "100").returncode == 2
assert invoke("random", "vector(0,1)", "--family", "gamma", "--seed", random_seed, "--precision", "100").returncode != 0
assert invoke("random", "vector(0.3)", "--family", "binomial", "--seed", random_seed, "--precision", "15").returncode != 0
assert invoke("random_choice", "vector()", "--seed", random_seed).returncode != 0
assert invoke("random_vector", "vector(1,0)", "--count", "0", "--seed", random_seed, "--precision", "15").returncode != 0
assert invoke("random_words", "vector(1)", "--count", "1", "--seed", random_seed).returncode != 0
assert invoke("random_words", "vector()", "--count", "1", "--seed", "-1").returncode != 0

# Numerical decompositions retain separate exact-rank and cutoff diagnostics.
for precision in [15, 100]:
    controls = ["--precision", str(precision), "--max-iterations", "100"]
    result = invoke("svd_numeric", "matrix(3,2,171/65,28/13,28/65,54/13,0,0)", *controls)
    assert result.returncode == 0, result
    singular = re.search(r"singular_values=vector\(([^)]*)\)", result.stdout)
    assert singular and [Decimal(part) for part in singular.group(1).split(",")] == [Decimal(5), Decimal(2)], result
    result = invoke("eigen_numeric", "matrix(2,2,2,1,1,2)", "--method", "symmetric",
                    "--vectors", "true", *controls)
    assert result.returncode == 0, result
    eigenvalues = re.search(r"values=vector\(([^)]*)\)", result.stdout)
    assert eigenvalues and [Decimal(part) for part in eigenvalues.group(1).split(",")] == [Decimal(1), Decimal(3)], result
    result = invoke("pinv_numeric", "matrix(2,2,1,2,2,4)", "--tolerance", "0", *controls)
    assert result.returncode == 0, result
    entries = result.stdout.strip()[7:-1].split(",")
    assert entries[:2] == ["2", "2"] and [Decimal(part) for part in entries[2:]] == [
        Decimal("0.04"), Decimal("0.08"), Decimal("0.08"), Decimal("0.16")], result
result = invoke("effective_rank", "matrix(2,2,1,0,0,1e-40)", "--tolerance", "0",
                "--precision", "15", "--max-iterations", "100")
assert result.returncode == 0 and result.stdout.strip() == "1", result
result = invoke("rank", "matrix(2,2,1,0,0,1e-40)")
assert result.returncode == 0 and result.stdout.strip() == "2", result
assert invoke("svd_numeric", "matrix(1,1,1)", "--max-iterations", "10").returncode == 2
assert invoke("svd_numeric", "matrix(1,1,1)", "--precision", "15").returncode == 2
assert invoke("svd_numeric", "matrix(1,1,1)", "--precision", "15", "--max-iterations", "0").returncode != 0
assert invoke("eigen_numeric", "matrix(2,2,1,1,0,2)", "--method", "symmetric",
              "--vectors", "true", "--precision", "15", "--max-iterations", "100").returncode != 0
assert invoke("eigen_numeric", "matrix(1,1,1)", "--method", "general",
              "--vectors", "invalid", "--precision", "15", "--max-iterations", "100").returncode != 0
assert invoke("pinv_numeric", "matrix(1,1,1)", "--precision", "15", "--max-iterations", "100").returncode != 0

series = invoke("convergence_test", "(-1)^k/k", "--variable", "k")
assert series.returncode == 0 and series.stdout.strip() == "convergent(leibniz)", series
total = invoke("sum", "sum(k,0,infinity(1),(1/2)^k)")
assert total.returncode == 0 and total.stdout.strip() == "2", total

inverse = invoke("revert_series", "vector(0,1,1)", "--order", "5")
assert inverse.returncode == 0 and inverse.stdout.strip() == "vector(0,1,-1,2,-5)", inverse
branches = invoke("puiseux", "y^2-x", "x", "y", "0", "2")
assert branches.returncode == 0 and branches.stdout.count("series(") == 2 and branches.stdout.count("O(") == 2, branches
crossing = invoke("intersection_multiplicity", "vector(y^2-x^3,y)", "--variable", "x", "--variable", "y",
                  "--right", "vector(0,0)")
assert crossing.returncode == 0 and crossing.stdout.strip() == "3", crossing
order = invoke("compare_scales", "exp(-1/x)", "x^10", "x")
assert order.returncode == 0 and order.stdout.strip() == "-1", order
for mode, expression, degree, at_one in [("inverse_series", "x+x^2", 3, 2),
                                         ("differentiate_series", "exp(x)", 2, Fraction(5, 2)),
                                         ("integrate_series", "x^2", 3, Fraction(1, 3))]:
    expansion = invoke(mode, expression, "x", str(degree))
    assert expansion.returncode == 0 and expansion.stdout.startswith("series("), expansion
    prefix, tail = arguments(expansion.stdout.strip())
    point = invoke("eval", prefix.replace("x", "1"))
    assert point.returncode == 0 and Fraction(point.stdout.strip()) == at_one, expansion
    assert tail == f"O((x^{degree+1}))", expansion
positive = invoke("asymptotic_series", "sqrt(x^2)/x", "x", "0")
assert positive.returncode == 0 and positive.stdout.strip() == "series(1,O((1/x)))", positive
expansion = invoke("asymptotic_series", "exp(exp(-1/x))", "x", "5")
assert expansion.returncode == 0 and expansion.stdout.startswith("series("), expansion
prefix, tail = arguments(expansion.stdout.strip())
assert tail == "O(((1/x)^6))", expansion
# Compare all coefficients in t = 1/x without depending on Horner grouping.
polynomial = prefix.replace("(1/x)", "t")
residual = invoke("expand", f"({polynomial})-exp(1)*(1-t+t^2-5/6*t^3+5/8*t^4-13/30*t^5)")
assert residual.returncode == 0 and residual.stdout.strip() == "0", (expansion, residual)
fractional = invoke("series", "(x^2+x^3)^(1/3)", "x", "2")
assert fractional.returncode == 0 and fractional.stdout.startswith("series("), fractional
polynomial, tail = arguments(fractional.stdout.strip())
assert "x^(2/3)" in polynomial and tail == "O((x^(8/3)))", fractional
coefficient = invoke("series_coefficient", "cos(sqrt(x))", "x", "n")
assert coefficient.returncode == 0 and coefficient.stdout.startswith("conditional("), coefficient
term, *conditions = arguments(coefficient.stdout.strip())
assert "(-1)^n" in term and set(conditions) == {"integer(n)", "nonnegative(n)"}, coefficient

forced = ("ode_constant_coefficients", "vector(1,2,1)", "--right", "cos(x)", "--variable", "x")
assert invoke(*forced, "--initial-time", "0").returncode == 2
ivp = invoke(*forced, "--initial-time", "0", "--initial-state", "vector(0,3/2)")
assert ivp.returncode == 0 and "linear_ivp(unique," in ivp.stdout, ivp

# Symbolic first-order domains are explicit; omitting one preserves Real.
for arguments in [
    ("ode_linear_first_order", "0", "--right", "1", "--variable", "x"),
    ("ode_variation", "1", "--right", "x", "--third", "0", "--variable", "x"),
    ("ode_separable", "0", "--variable", "x", "--variable", "y"),
    ("ode_homogeneous", "y/x", "--variable", "x", "--variable", "y"),
    ("ode_bernoulli", "0", "--right", "0", "--variable", "x", "--variable", "y", "--exponent", "2"),
    ("ode_exact", "0", "--right", "1", "--variable", "x", "--variable", "y"),
    ("ode_integrating_factor", "0", "--right", "1", "--variable", "x", "--variable", "y"),
    ("ode_classify_first_order", "y", "--variable", "x", "--variable", "y"),
    ("ode_recognize_first_order", "y", "--strategy", "linear", "--variable", "x", "--variable", "y"),
    ("ode_recognize_exact", "0", "--right", "1", "--variable", "x", "--variable", "y"),
]:
    default = invoke(*arguments)
    real = invoke(*arguments, "--domain", "real")
    complex_domain = invoke(*arguments, "--domain", "complex")
    assert default.returncode == real.returncode == complex_domain.returncode == 0, (
        arguments, default, real, complex_domain)
    assert default.stdout == real.stdout, (arguments, default, real)
    assert "unevaluated(" not in complex_domain.stdout, (arguments, complex_domain)
    assert invoke(*arguments, "--domain", "integer").returncode == 2
    assert invoke(*arguments, "--domain", "complex", "--domain", "real").returncode == 2
complex_forcing = ("ode_linear_first_order", "0", "--right", "complex(0,1)", "--variable", "x")
assert invoke(*complex_forcing).stderr.startswith("Domain")
solution = invoke(*complex_forcing, "--domain", "complex")
assert solution.returncode == 0 and solution.stdout.strip() == (
    "linear_family(local,basis(1),particular((complex(0,1)*x)))"
), solution
assert invoke("ode_classify_higher_order", "vector(1,1)", "--variable", "x",
              "--domain", "complex").returncode == 2
