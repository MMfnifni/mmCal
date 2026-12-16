// Regression tests for evaluator.
#include "evaluator_tests.hpp"

#include "builtins/names.hpp"
#include "error/error_message.hpp"
#include "evaluation/environment.hpp"
#include "evaluation/evaluator.hpp"
#include "formatting/expr_formatter.hpp"
#include "kernel/kernel_session.hpp"
#include "solver/solution_set.hpp"
#include "numeric/big_int.hpp"
#include "numeric/number.hpp"
#include "numeric/rational.hpp"
#include "syntax/lexer.hpp"
#include "syntax/lowerer.hpp"
#include "syntax/parser.hpp"
#include "test_framework.hpp"

#include <algorithm>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace mmcal::tests {
namespace {

using expression::Expr;
using expression::Symbol;
using numeric::BigInt;
using numeric::Number;
using numeric::Rational;

[[nodiscard]] Expr integer(std::int64_t value) {
    return Expr{Number{BigInt{value}}};
}

[[nodiscard]] Expr rational(std::int64_t numerator, std::int64_t denominator) {
    return Expr{Number{Rational{BigInt{numerator}, BigInt{denominator}}}};
}

[[nodiscard]] Expr call(std::string_view head, std::vector<Expr> arguments) {
    return Expr::call(Symbol{head}, std::move(arguments));
}

[[nodiscard]] std::string evaluateText(
    std::string text,
    evaluation::Environment& environment) {
    auto sourceText = std::make_shared<const std::string>(std::move(text));
    syntax::Lexer lexer{*sourceText};
    syntax::Parser parser{sourceText, lexer.tokenize()};
    const syntax::SyntaxTree tree = parser.parse();
    syntax::Lowerer lowerer;
    syntax::LoweringResult lowered = lowerer.lowerTracked(tree);
    evaluation::Evaluator evaluator{environment};
    return formatting::formatExpr(evaluator.evaluate(lowered.expression, lowered.origins));
}

[[nodiscard]] error::CalcError evaluateTextError(
    std::string text,
    evaluation::Environment& environment) {
    auto sourceText = std::make_shared<const std::string>(std::move(text));

    try {
        syntax::Lexer lexer{*sourceText};
        syntax::Parser parser{sourceText, lexer.tokenize()};
        const syntax::SyntaxTree tree = parser.parse();
        syntax::Lowerer lowerer;
        syntax::LoweringResult lowered = lowerer.lowerTracked(tree);
        evaluation::Evaluator evaluator{environment};
        static_cast<void>(evaluator.evaluate(lowered.expression, lowered.origins));
    }
    catch (const error::CalcError& exception) {
        return exception;
    }

    throw std::logic_error("Expected CalcError was not thrown");
}

} // namespace

void runEvaluatorTests(TestRunner& tests) {
    using builtins::names::add;
    using builtins::names::divide;
    using builtins::names::factorial;
    using builtins::names::multiply;
    using builtins::names::negate;
    using builtins::names::power;
    using builtins::names::set;
    using builtins::names::sqrt;
    using builtins::names::subtract;
    using evaluation::Environment;
    using evaluation::Evaluator;
    using formatting::formatExpr;

    Environment environment;
    Evaluator evaluator{environment};

    tests.expectEqual(formatExpr(evaluator.evaluate(integer(42))), "42", "Evaluator: leaves numbers unchanged");
    tests.expectEqual(formatExpr(evaluator.evaluate(Expr{true})), "True", "Evaluator: leaves booleans unchanged");
    tests.expectEqual(formatExpr(evaluator.evaluate(Expr{Symbol{"Pi"}})), "Pi", "Evaluator: preserves known symbolic constants");
    tests.expectEqual(formatExpr(evaluator.evaluate(Expr{Symbol{"unknown"}})), "unknown",
        "Evaluator: temporarily preserves unbound symbols for symbolic evaluation");

    environment.set(Symbol{"x"}, integer(3));
    environment.set(Symbol{"y"}, Expr{Symbol{"x"}});
    environment.set(Symbol{"q"}, Expr{Symbol{"Pi"}});
    environment.set(Symbol{"a"}, Expr{Symbol{"Pi"}});
    environment.set(Symbol{"b"}, Expr{Symbol{"E"}});
    environment.set(Symbol{"c"}, integer(5));
    environment.set(Symbol{"d"}, integer(2));
    tests.expectEqual(formatExpr(evaluator.evaluate(Expr{Symbol{"y"}})), "3", "Evaluator: resolves chained symbols");

    const Expr assigned = evaluator.evaluate(call(set, {Expr{Symbol{"z"}}, rational(1, 3)}));
    tests.expectEqual(formatExpr(assigned), "1/3", "Evaluator: Set returns assigned value");
    tests.expectEqual(formatExpr(evaluator.evaluate(Expr{Symbol{"z"}})), "1/3", "Evaluator: Set stores assigned value");

    tests.expectThrows<error::CalcError>([&] {
        static_cast<void>(evaluator.evaluate(call(set, {integer(1), integer(2)})));
    }, "Evaluator: Set requires symbol first argument");

    tests.expectThrows<error::CalcError>([&] {
        static_cast<void>(evaluator.evaluate(call(set, {Expr{Symbol{"Pi"}}, integer(3)})));
    }, "Evaluator: Set rejects protected predefined symbols");

    tests.expectEqual(
        formatExpr(evaluator.evaluate(call(add, {integer(2), integer(3), rational(1, 2)}))),
        "11/2",
        "Evaluator: adds exact numeric arguments");
    tests.expectEqual(
        formatExpr(evaluator.evaluate(call(add, {Expr{Symbol{"q"}}, integer(0)}))),
        "Pi",
        "Evaluator: removes additive zero");
    tests.expectEqual(
        formatExpr(evaluator.evaluate(call(add, {
            call(add, {Expr{Symbol{"a"}}, integer(2)}),
            integer(3)
        }))),
        "Pi+5",
        "Evaluator: flattens nested addition and combines numbers");

    Environment simplificationEnvironment;
    tests.expectEqual(
        evaluateText("exp[log[Pi]]", simplificationEnvironment),
        std::string{"Pi"},
        "Evaluator: shared Simplifier combines Exp and principal Log safely");
    tests.expectEqual(
        evaluateText("log[exp[2]]", simplificationEnvironment),
        std::string{"2"},
        "Evaluator: shared Simplifier uses real-domain knowledge for Log[Exp[x]]");

    tests.expectEqual(
        formatExpr(evaluator.evaluate(call(subtract, {integer(7), rational(1, 2)}))),
        "13/2",
        "Evaluator: subtracts exact numbers");
    tests.expectEqual(
        formatExpr(evaluator.evaluate(call(subtract, {Expr{Symbol{"q"}}, Expr{Symbol{"q"}}}))),
        "0",
        "Evaluator: simplifies equal-expression subtraction");

    tests.expectEqual(
        formatExpr(evaluator.evaluate(call(multiply, {integer(2), rational(3, 4)}))),
        "3/2",
        "Evaluator: multiplies exact numbers");
    tests.expectEqual(
        formatExpr(evaluator.evaluate(call(multiply, {Expr{Symbol{"q"}}, integer(1)}))),
        "Pi",
        "Evaluator: removes multiplicative one");
    tests.expectEqual(
        formatExpr(evaluator.evaluate(call(multiply, {Expr{Symbol{"q"}}, integer(0)}))),
        "0",
        "Evaluator: short-circuits multiplication by zero");

    tests.expectEqual(
        formatExpr(evaluator.evaluate(call(divide, {integer(7), integer(2)}))),
        "7/2",
        "Evaluator: keeps division exact");
    tests.expectEqual(
        formatExpr(evaluator.evaluate(call(divide, {integer(1), integer(0)}))),
        "ComplexInfinity",
        "Evaluator: maps a nonzero exact value divided by zero to ComplexInfinity");

    tests.expectEqual(formatExpr(evaluator.evaluate(call(power, {integer(2), integer(100)}))),
        "1267650600228229401496703205376", "Evaluator: exact positive integer power");
    tests.expectEqual(formatExpr(evaluator.evaluate(call(power, {integer(2), integer(-3)}))),
        "1/8", "Evaluator: exact negative integer power");
    tests.expectEqual(formatExpr(evaluator.evaluate(call(power, {rational(2, 3), integer(4)}))),
        "16/81", "Evaluator: exact rational power");
    tests.expectEqual(formatExpr(evaluator.evaluate(call(power, {
        Expr{Number::complex(numeric::RealNumber{}, numeric::RealNumber{BigInt{1}})},
        integer(4)
    }))), "1", "Evaluator: exact imaginary-unit power");
    tests.expectEqual(
        formatExpr(evaluator.evaluate(call(power, {integer(0), integer(0)}))),
        "Indeterminate",
        "Evaluator: treats zero power zero as Indeterminate");
    tests.expectEqual(
        formatExpr(evaluator.evaluate(call(power, {integer(0), integer(-1)}))),
        "ComplexInfinity",
        "Evaluator: maps a negative power of zero to ComplexInfinity");
    tests.expectEqual(formatExpr(evaluator.evaluate(call(power, {integer(2), rational(1, 2)}))),
        "sqrt[2]", "Evaluator: half power uses principal square root semantics");
    tests.expectEqual(formatExpr(evaluator.evaluate(call(power, {integer(-2), rational(1, 2)}))),
        "I sqrt[2]", "Evaluator: negative half power promotes to principal complex root");

    tests.expectEqual(formatExpr(evaluator.evaluate(call(factorial, {integer(0)}))), "1", "Evaluator: zero factorial");
    tests.expectEqual(formatExpr(evaluator.evaluate(call(factorial, {integer(20)}))),
        "2432902008176640000", "Evaluator: exact factorial");
    tests.expectThrows<error::CalcError>([&] {
        static_cast<void>(evaluator.evaluate(call(factorial, {integer(-1)})));
    }, "Evaluator: rejects negative factorial");
    tests.expectThrows<error::CalcError>([&] {
        static_cast<void>(evaluator.evaluate(call(factorial, {rational(1, 2)})));
    }, "Evaluator: factorial requires integer");

    tests.expectEqual(formatExpr(evaluator.evaluate(call(negate, {integer(5)}))), "-5", "Evaluator: negates number");
    tests.expectEqual(formatExpr(evaluator.evaluate(call(sqrt, {integer(144)}))), "12", "Evaluator: exact integer sqrt");
    tests.expectEqual(formatExpr(evaluator.evaluate(call(sqrt, {rational(9, 16)}))), "3/4", "Evaluator: exact rational sqrt");
    tests.expectEqual(formatExpr(evaluator.evaluate(call(sqrt, {integer(-9)}))), "3I", "Evaluator: exact negative sqrt");
    tests.expectEqual(formatExpr(evaluator.evaluate(call(sqrt, {integer(2)}))), "sqrt[2]", "Evaluator: preserves irrational sqrt");
    tests.expectEqual(formatExpr(evaluator.evaluate(call(sqrt, {
        Expr{Number::complex(numeric::RealNumber{BigInt{3}}, numeric::RealNumber{BigInt{4}})}
    }))), "2+I", "Evaluator: exact principal sqrt closes over rational complex components");
    tests.expectEqual(formatExpr(evaluator.evaluate(call(sqrt, {
        Expr{Number::complex(numeric::RealNumber{BigInt{-3}}, numeric::RealNumber{BigInt{-4}})}
    }))), "1-2I", "Evaluator: exact principal sqrt chooses lower-half-plane imaginary sign");

    tests.expectEqual(evaluateText("1 < 2 <= 2", environment), "True", "Evaluator: exact comparison chain");
    tests.expectEqual(evaluateText("2 == 2", environment), "True", "Evaluator: exact equality");
    tests.expectEqual(evaluateText("2 != 2", environment), "False", "Evaluator: exact inequality");
    tests.expectEqual(evaluateText("Pi ^ 2 == Pi * Pi", environment),
        "True", "Evaluator: structural multiplication normalization can prove exact equality");

    tests.expectThrows<error::CalcError>([&] {
        static_cast<void>(evaluator.evaluate(call("unknownFunction", {integer(1)})));
    }, "Evaluator: rejects unknown functions");

    environment.set(Symbol{"cycleA"}, Expr{Symbol{"cycleB"}});
    environment.set(Symbol{"cycleB"}, Expr{Symbol{"cycleA"}});
    tests.expectThrows<error::CalcError>([&] {
        static_cast<void>(evaluator.evaluate(Expr{Symbol{"cycleA"}}));
    }, "Evaluator: detects cyclic symbol definitions");

    const error::CalcError domainError = evaluateTextError("1 + log[3 - 3]", environment);
    tests.expect(domainError.type() == error::CalcErrorType::Domain,
        "Evaluator: function-domain error keeps domain type");
    tests.expect(domainError.span().has_value(),
        "Evaluator: function-domain error has source span");
    if (domainError.span()) {
        tests.expectEqual(domainError.span()->begin.column, std::size_t{5},
            "Evaluator: function-domain error points to the failing call");
        tests.expectEqual(domainError.span()->end.column, std::size_t{15},
            "Evaluator: function-domain error covers the failing call");
    }

    tests.expectEqual(evaluateText("2+missing", environment), "missing+2",
        "Evaluator: unbound symbols are temporarily preserved as free symbols");

    tests.expectEqual(formatExpr(call("f", {integer(2)})), "f[2]", "Formatter: uses brackets for function calls");
    tests.expectEqual(formatExpr(call(sqrt, {integer(2)})), "sqrt[2]", "Formatter: uses brackets for builtin functions");

    {
        kernel::KernelSession session;
        const auto roundTrip = [&](std::string_view source) {
            const Expr original = session.evaluate(source);
            const std::string input = formatExpr(session.evaluate("inputForm[%]"));
            const Expr restored = session.evaluate(input);
            tests.expect(restored.isSolutionSet(), "InputForm: reconstruction produces a SolutionSet");
            if (!restored.isSolutionSet()) return;
            tests.expectEqual(formatExpr(restored), formatExpr(original),
                "InputForm: preserves solution outcomes, values and conditions");
            const auto variables = original.asSolutionSet().variables();
            const auto readVariables = restored.asSolutionSet().variables();
            tests.expect(variables.size() == readVariables.size()
                && std::equal(variables.begin(), variables.end(), readVariables.begin()),
                "InputForm: preserves solver variables, order and domains");
        };
        roundTrip("solve[x==x,x,Real]");
        roundTrip("solve[x^2==-1,x,Real]");
        roundTrip("solve[(x-2)^3==0,x]");
        roundTrip("solve[sin[x]==0,x,Real]");
        roundTrip("solve[a*x+b==0,x]");
        roundTrip("solve[x^2<=1,x,Real]");
        roundTrip("solve[{x+y==3,x-y==1},{y,x},Real]");
        static_cast<void>(session.evaluate("k:=7"));
        const auto family = session.evaluate("{x == Pi k where k in Integer}");
        tests.expectEqual(formatExpr(family), "{x == Pi k where k in Integer}",
            "Copied solution: an assigned free parameter stays bound");
        tests.expectEqual(formatExpr(session.evaluate("{x in Real if x >= 0 && x < 2}")),
            "{x in Real if x >= 0 && x < 2}", "Copied solution: interval conditions retain both endpoints");
        tests.expectEqual(formatExpr(session.evaluate("solutionValues[{x == 2 (multiplicity 3)},x]")),
            "{2}", "Copied solution: multiplicity stays separate from the value");
        tests.expectEqual(formatExpr(session.evaluate(
            "solutionValues[solutionSet[{x in Real},{x==1/3}],x]")),
            "{1/3}", "Explicit solution: reconstructs exact rationals");
        tests.expectThrows<error::CalcError>([&] {
            static_cast<void>(session.evaluate("solutionSet[{x in Real},{y==1}]"));
        }, "Explicit solution: rejects bindings outside the declared variables");
        tests.expectEqual(formatExpr(session.evaluate("{2if[True,3,4]}")), "{6}",
            "Copied solution: contextual if does not consume an ordinary function call");
        const auto region = session.evaluate("{x in Real, y in Real if x>0 && y>0}");
        tests.expect(region.asSolutionSet().branches().size() == 1
            && region.asSolutionSet().branches().front().freeVariables.size() == 2,
            "Copied solution: one guarded region owns both free variables");
        tests.expectEqual(formatExpr(session.evaluate("UnresolvedSolutionSet[x] if a!=0")),
            "UnresolvedSolutionSet[x] if a != 0", "Copied solution: qualified unresolved result");
        tests.expectThrows<error::CalcError>([&] {
            static_cast<void>(session.evaluate("{x==2 where k in unknownDomain}"));
        }, "Copied solution: an invalid where domain is not multiplied into the binding");
        tests.expectThrows<error::CalcError>([&] {
            static_cast<void>(session.evaluate("solutionSet[{x in Real},{x==I}]"));
        }, "Explicit solution: rejects a numeric binding outside the domain");
        tests.expectThrows<error::CalcError>([&] {
            static_cast<void>(session.evaluate("inputForm[N[solve[x^2==2,x]]]"));
        }, "InputForm: rounded approximations cannot silently become exact rational literals");
        const auto aggregate = session.evaluate("{solve[x==x,x,Real],solve[x^2==-1,x,Real]}");
        const auto copied = session.evaluate(formatExpr(session.evaluate("inputForm[%]")));
        tests.expect(copied == aggregate, "InputForm: nested empty and universal sets retain their types");
    }

    {
        kernel::KernelSession session;
        const auto check = [&](std::string_view declaration, std::string_view invocation,
                               std::string_view expected, std::string_view message) {
            static_cast<void>(session.evaluate(declaration));
            const auto actual = session.evaluate(invocation);
            const auto reference = session.evaluate(expected);
            tests.expect(actual == reference, message);
        };
        check("primitive[t]:=integrate[t*x,{x,0,1}]", "primitive[x]", "x/2",
            "Function arguments remain free under a definite integral");
        check("primitive[t]:=integrate[t*x,{x,0,1}]", "D[primitive[x],x]", "1/2",
            "A derivative sees the caller variable after a definite integral");
        check("bounds[t]:=integrate[t*x,{x,0,t}]", "bounds[x]", "x^3/2",
            "A bound containing the formal argument stays in caller scope");
        check("primitive[t]:=integrate[t*x,x]", "primitive[x]==x^3/2", "True",
            "An indefinite integral returns its original public coordinate");
        check("s[t]:=sum[t*x,{x,1,3}]", "s[x]", "6*x",
            "Sum does not capture a caller variable");
        check("p[t]:=prod[t+x,{x,1,2}]", "p[x]", "(x+1)*(x+2)",
            "Product does not capture a caller variable");
        check("q[t]:=D[t*x^2,x]", "q[x]", "2*x^2",
            "A derivative restores the public coordinate in its result");
        check("q[x]:=D[x^2,x]", "q[3]", "2*x",
            "A calculus coordinate shadows a same-named formal parameter");
        check("k[t]:=limit[t*x,x,3]", "k[x]", "3*x",
            "Limit does not capture a caller variable");
        check("nested[t]:=limit[D[t*x^2,x],y,0]", "nested[x]", "2*x^2",
            "An enclosing limit retains the argument scope of a held derivative");
        check("v[t]:=grad[t*x*y,{x,y}]", "v[x]", "{x*y,x^2}",
            "Vector derivatives keep all declared coordinates separate from the argument");
        check("tab[t]:=table[t+x,{x,1,2}]", "tab[x]", "{x+1,x+2}",
            "Table keeps the symbolic part of a caller argument");
        check("compose[t]:=D[t*x,x]", "compose[x+xLocal1]", "x+xLocal1",
            "A generated coordinate cannot collide with an argument symbol");
        check("rootsFor[t]:=solve[x==t,x]", "solutionValues[rootsFor[x]]", "{x}",
            "Solving for a local coordinate preserves the argument on the right-hand side");
        static_cast<void>(session.evaluate("coefficient:=xLocal1"));
        check("collision[t]:=D[t*x*coefficient,x]", "collision[x]", "x*xLocal1",
            "A generated coordinate cannot capture a free symbol in a saved coefficient");
        static_cast<void>(session.evaluate("held[t]:=integrate[sin[t*x^2],{x,0,1}]"));
        const auto held = session.evaluate("held[x]");
        tests.expect(held.isCall() && held.asCall().head.view() == "integrate"
            && held.asCall().arguments[1].asArray().element(0).asSymbol().view() != "x"
            && session.evaluate(formatExpr(held)) == held,
            "An unevaluated integral keeps a distinct dummy variable when copied back as input");
    }

    evaluator.setDepthLimit(2);
    tests.expectThrows<error::CalcError>([&] {
        static_cast<void>(evaluator.evaluate(call(add, {call(add, {integer(1), integer(2)}), integer(3)})));
    }, "Evaluator: enforces depth limit");
    evaluator.setDepthLimit(1024);

    tests.expectThrows<std::invalid_argument>([&] {
        evaluator.setDepthLimit(0);
    }, "Evaluator: rejects zero depth limit");
}

} // namespace mmcal::tests
