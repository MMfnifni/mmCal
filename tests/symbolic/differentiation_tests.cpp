// Regression tests for differentiation.
#include "differentiation_tests.hpp"

#include "evaluation/builtin_registry.hpp"
#include "error/error_message.hpp"
#include "expression/expr.hpp"
#include "expression/exact_value.hpp"
#include "formatting/expr_formatter.hpp"
#include "mathematics/angle.hpp"
#include "mathematics/math_registry.hpp"
#include "kernel/kernel_session.hpp"
#include "symbolic/differentiation.hpp"
#include "symbolic/substitution.hpp"
#include "symbols/symbol_table.hpp"
#include "test_framework.hpp"

#include <string>
#include <utility>
#include <vector>

namespace mmcal::tests {

void runDifferentiationTests(TestRunner& tests) {
    {
        kernel::KernelSession parameter;
        const auto evaluate=[&](const std::string& input) {return formatting::formatExpr(parameter.evaluate(input));};
        for (const auto& [input,expected]:{
            std::pair{"D[integrate[cases[a if t<a;0],{t,0,1}],a,{a>0,a<1}]","2a"},
            std::pair{"D[integrate[cases[1 if t<a;0],{t,0,1}],a,{a>0,a<1}]","1"},
            std::pair{"D[integrate[abs[t-a],{t,0,1}],a,{a>0,a<1}]","2a-1"},
            std::pair{"D[integrate[t*a,{t,a,a^2}],a]","-3a^2/2+5a^4/2"},
            std::pair{"D[integrate[f[t,a],{t,a,a^2}],a]","2a f[a^2, a]-f[a, a]+integrate[D[f[t, a], a], {t, a, a^2}]"},
            std::pair{"D[integrate[f[t],{t,sin[a],a^2}],a]","2a f[a^2]-cos[a]f[sin[a]]"},
            std::pair{"D[integrate[f[t,a],{t,0,1}],a,element[a,Real]]","integrate[D[f[t, a], a], {t, 0, 1}]"}})
            tests.expectEqual(evaluate(input),std::string{expected},"parameter and moving-endpoint differentiation: "+std::string{input});
        tests.expect(evaluate("D[integrate[cases[f[t,a] if t<a;0],{t,0,1}],a,{a>0,a<1}]").starts_with("D["),
            "an unproved moving jump retains the outer derivative");
        const std::string entireDerivative="cases[1/2 if a == 0; 1/a^2+(a exp[a]-exp[a])/a^2 if a != 0]";
        tests.expectEqual(evaluate("D[integrate[exp[a*t],{t,0,1}],a]"),entireDerivative,
            "a formal exponential parameter keeps its value at zero without a real assumption");
        tests.expectEqual(evaluate("D[integrate[exp[a*t],{t,0,1}],a,element[a,Complex]]"),entireDerivative,
            "compact entire parameter differentiation also accepts complex parameters");
        tests.expect(evaluate("D[limit[f[t,a],{t,Infinity,1}],a]").starts_with("D[limit["),
            "an unresolved Limit iterator is not treated as a Leibniz integral iterator");
        {
            symbols::SymbolTable heldSymbols;
            const auto t=heldSymbols.intern("t"),a=heldSymbols.intern("a"),f=heldSymbols.intern("f");
            const auto& builtins=parameter.builtinRegistry();
            const auto heldLimit=expression::Expr::call(builtins.symbol(evaluation::BuiltinId::Limit),{
                expression::Expr::call(f,{expression::Expr{t},expression::Expr{a}}),
                expression::Expr::array({3},{expression::Expr{t},expression::exact::integer(0),expression::exact::integer(1)})});
            const auto derivative=symbolic::differentiateExpression(heldLimit,a,builtins,parameter.mathRegistry(),
                mathematics::AngleSemantics{mathematics::AngleUnit::Radian});
            tests.expect(builtins.isCallTo(derivative,evaluation::BuiltinId::Derivative),
                "the direct symbolic API preserves D of a two-argument Limit AST");
        }
        for (int order=0;order<=3;++order) {
            parameter.clearDefinitions();
            static_cast<void>(evaluate("p:=D[integrate[exp[a*t],{t,0,1}],{a,"+std::to_string(order)+"},element[a,Real]]"));
            tests.expect(parameter.diagnostics().empty(),"compact entire exponential moment has no derivative warning");
            static_cast<void>(evaluate("a:=0"));
            tests.expectEqual(evaluate("p"),evaluate("1/"+std::to_string(order+1)),
                "exponential parameter moment at zero, order "+std::to_string(order));
        }
        parameter.clearDefinitions();
        static_cast<void>(evaluate("p:=D[integrate[t*exp[a*t],{t,0,1}],a,element[a,Real]]"));
        static_cast<void>(evaluate("a:=0"));
        tests.expectEqual(evaluate("p"),std::string{"1/3"},"polynomial exponential moment preserves its zero-parameter slope");
        parameter.clearDefinitions();
        tests.expect(evaluate("D[integrate[abs[t-a],{t,0,1}],a]").starts_with("D["),
            "unknown moving boundary location is not silently differentiated branch by branch");
    }

    // Check extension values separately from nearby derivatives; an isolated branch must not be differentiated as a constant.
    const auto checkBoundary = [&](const std::string& function, int order, const std::string& expected,
        mathematics::AngleUnit unit = mathematics::AngleUnit::Radian) {
        kernel::KernelSession session;
        session.setDefaultAngleUnit(unit);
        const std::string request = "D[" + function + ",{x," + std::to_string(order) + "}]";
        static_cast<void>(session.evaluate("p:=" + request));
        tests.expect(session.diagnostics().empty(), "certified boundary derivative resolves: " + request);
        static_cast<void>(session.evaluate("x:=0"));
        tests.expectEqual(formatting::formatExpr(session.evaluate("N[p,40]")),
            formatting::formatExpr(session.evaluate("N[" + expected + ",40]")), "boundary coefficient: " + request);
    };
    checkBoundary("cases[sin[x]/x if x!=0;1 if x==0]", 1, "0");
    checkBoundary("cases[sin[x]/x if x!=0;1 if x==0]", 2, "-1/3");
    checkBoundary("cases[sin[x]/x if x!=0;1 if x==0]", 3, "0");
    checkBoundary("cases[(exp[x]-1)/x if x!=0;1 if x==0]", 1, "1/2");
    checkBoundary("cases[(exp[x]-1)/x if x!=0;1 if x==0]", 2, "1/3");
    checkBoundary("cases[(exp[x]-1-x-x^2/2)/x^3 if x!=0;1/6 if x==0]", 1, "1/24");
    checkBoundary("cases[(sin[x]-x)/x^3 if x!=0;-1/6 if x==0]", 1, "0");
    checkBoundary("cases[log[1+x]/x if x!=0;1 if x==0]", 1, "-1/2");
    checkBoundary("cases[log[1+x]/x if x!=0;1 if x==0]", 2, "2/3");
    checkBoundary("cases[atan[x]/x if x!=0;1 if x==0]", 2, "-2/3");
    checkBoundary("cases[sin[x] if x>=0;x if x<0]", 2, "0");
    checkBoundary("cases[{sin[x]/x,(exp[x]-1)/x} if x!=0;{1,1} if x==0]", 1, "{0,1/2}");
    checkBoundary("cases[sin[x Rad]/x if x!=0;1 if x==0]", 2, "-1/3", mathematics::AngleUnit::Degree);
    checkBoundary("cases[sin[x]/x if x!=0;Pi/180 if x==0]", 2,
        "-(Pi/180)^3/3", mathematics::AngleUnit::Degree);
    checkBoundary("cases[atan[x]/x if x!=0;200/Pi if x==0]", 1,
        "0", mathematics::AngleUnit::Gradian);
    {
        kernel::KernelSession session;
        const auto eval = [&](const std::string& source) { return formatting::formatExpr(session.evaluate(source)); };
        for (const std::string source : {
            "cases[sin[x]/x if x!=0;2 if x==0]",
            "cases[sin[1/x] if x!=0;0 if x==0]",
            "cases[exp[-1/x^2] if x!=0;0 if x==0]",
            "cases[log[x-1] if x>=0;log[-1-x] if x<0]",
            "cases[sin[x] if x>=0;2*x if x<0]",
            "cases[f[x] if x>=0;x if x<0]"}) {
            tests.expect(eval("D[" + source + ",x]").find("D[") != std::string::npos
                && !session.diagnostics().empty(), "unproved or nonsmooth boundary stays held: " + source);
        }
        tests.expect(eval("D[cases[sin[x]/x if x!=0],x]").find("x == 0") == std::string::npos,
            "boundary differentiation does not fill a missing source point");
        tests.expect(eval("D[abs[x]^3,x]").find("D[") != std::string::npos,
            "absolute powers require a real-valued curve");
        static_cast<void>(session.evaluate("p:=D[abs[x]^3,x,element[x,Real]]"));
        static_cast<void>(session.evaluate("q:=D[abs[x]^3,{x,2},element[x,Real]]"));
        static_cast<void>(session.evaluate("x:=0"));
        tests.expectEqual(eval("p"), std::string{"0"}, "absolute cube has zero slope at its real zero");
        tests.expectEqual(eval("q"), std::string{"0"}, "absolute cube has zero second derivative at its real zero");
        session.clearDefinitions();
        tests.expectEqual(eval("D[abs[x]^4,x,element[x,Real]]"), std::string{"4x^3"},
            "even absolute powers use the real polynomial identity");
        tests.expect(eval("D[abs[x]^3,{x,3},element[x,Real]]").find("D[") != std::string::npos,
            "absolute cube does not acquire a third derivative at zero");
        tests.expectEqual(eval("D[integrate[f[t],{t,0,x}],x]"), std::string{"f[x]"},
            "integral functions use the upper boundary of their bound variable");
        tests.expectEqual(eval("D[integrate[f[x],{x,0,x}],x]"), std::string{"f[x]"},
            "an integral's bound symbol is not an external parameter when names coincide");
        tests.expectEqual(eval("D[integrate[f[t],{t,x,x^2}],x]"), std::string{"2x f[x^2]-f[x]"},
            "integral functions retain both variable endpoints");
        tests.expectEqual(eval("D[integrate[x*f[t],{t,0,x}],x]"),
            std::string{"x f[x]+integrate[f[t], {t, 0, x}]"},
            "Leibniz differentiation retains the parameter integral");
        static_cast<void>(session.evaluate("x:=7"));
        static_cast<void>(session.evaluate("t:=11"));
        tests.expectEqual(eval("D[integrate[f[t],{t,0,x}],x]"), std::string{"f[x]"},
            "integral differentiation protects both control and bound symbols");
    }
    symbols::SymbolTable symbols;
    const auto builtins = evaluation::BuiltinRegistry::defaults(symbols);
    const auto mathematics = mathematics::MathRegistry::defaults(symbols, builtins);
    const expression::Symbol x = symbols.intern("x");

    const expression::Expr bareSin = expression::Expr::call(
        builtins.symbol(evaluation::BuiltinId::Sin), {expression::Expr{x}});

    const expression::Expr degreeDerivative = symbolic::differentiateExpression(
        bareSin, x, builtins, mathematics,
        mathematics::AngleSemantics{mathematics::AngleUnit::Degree});
    tests.expectEqual(
        formatting::formatExpr(degreeDerivative),
        std::string{"Pi cos[x]/180"},
        "Differentiation: bare trig uses Degree scale in Degree mode");

    const expression::Expr radianDerivative = symbolic::differentiateExpression(
        bareSin, x, builtins, mathematics,
        mathematics::AngleSemantics{mathematics::AngleUnit::Radian});
    tests.expectEqual(
        formatting::formatExpr(radianDerivative),
        std::string{"cos[x]"},
        "Differentiation: bare trig has unit scale in Radian mode");

    const expression::Expr explicitRadian = expression::Expr::call(
        builtins.symbol(evaluation::BuiltinId::UnitApplied),
        {expression::Expr{x}, expression::Expr{std::string{"Rad"}}});
    const expression::Expr explicitSin = expression::Expr::call(
        builtins.symbol(evaluation::BuiltinId::Sin), {explicitRadian});
    const expression::Expr explicitDerivative = symbolic::differentiateExpression(
        explicitSin, x, builtins, mathematics,
        mathematics::AngleSemantics{mathematics::AngleUnit::Degree});
    tests.expectEqual(
        formatting::formatExpr(explicitDerivative),
        std::string{"cos[x Rad]"},
        "Differentiation: explicit Radian overrides the Degree default");

    // Compare against derivatives of independently known explicit branches rather than duplicating primitive-expression goldens.
    const auto checkCurve = [&](const std::string& request, const std::string& reference,
        const std::vector<std::pair<std::string, std::string>>& bindings,
        mathematics::AngleUnit unit = mathematics::AngleUnit::Radian) {
        kernel::KernelSession session;
        session.setDefaultAngleUnit(unit);
        const auto value = session.evaluate(request);
        const auto printed = formatting::formatExpr(value);
        const bool solved = session.diagnostics().empty()
            && printed.find("implicitD[") == std::string::npos
            && printed.find("inverseD[") == std::string::npos
            && printed.find("parametricD[") == std::string::npos;
        tests.expect(solved, "curve derivative evaluates: " + request);
        if (!solved) return;
        // Reparse the representation a user would save before substitution.
        auto actual = session.parseExpression(printed);
        auto expected = session.evaluate(reference);
        for (const auto& [name, source] : bindings) {
            const auto symbol = session.symbolTable().find(name);
            const auto point = session.evaluate(source);
            actual = symbolic::substituteSymbol(actual, symbol, point);
            expected = symbolic::substituteSymbol(expected, symbol, point);
        }
        const auto numeric = [&](const expression::Expr& expr) {
            return formatting::formatExpr(session.evaluate("N[" + formatting::formatExpr(expr) + ",40]"));
        };
        const auto number = numeric(actual);
        tests.expect(number.find("cases[") == std::string::npos && number != "Indeterminate",
            "reparsed curve derivative reaches a regular numeric value: " + request);
        const auto comparable = [](std::string value) {
            const auto dot = value.find('.');
            // Do not distinguish exact integers from certified decimal integers representing the same value.
            if (dot != std::string::npos && value.find_first_not_of('0', dot + 1) == std::string::npos)
                value.erase(dot);
            return value;
        };
        tests.expectEqual(comparable(number), comparable(numeric(expected)),
            "curve derivative agrees with an independent explicit branch: " + request);
    };
    for (const auto n : {1, 2, 3, 4, 5}) {
        const auto order = std::to_string(n);
        for (const auto point : {"0", "3/5", "-3/5"}) {
            checkCurve("implicitD[x^2+y^2==1,y,{x," + order + "}]",
                "D[sqrt[1-x^2],{x," + order + "}]",
                {{"x", point}, {"y", "sqrt[1-(" + std::string{point} + ")^2]"}});
            checkCurve("implicitD[x^2+y^2-1,y,{x," + order + "}]",
                "D[-sqrt[1-x^2],{x," + order + "}]",
                {{"x", point}, {"y", "-sqrt[1-(" + std::string{point} + ")^2]"}});
        }
        for (const auto point : {"-8", "-1", "1", "8"})
            checkCurve("implicitD[y^3==x,y,{x," + order + "}]",
                "D[cbrt[x],{x," + order + "}]", {{"x", point}, {"y", "cbrt[" + std::string{point} + "]"}});
        for (const auto point : {"1/3", "2", "1/2+I/3"})
            checkCurve("implicitD[y==x^3+x,y,{x," + order + "}]",
                "D[x^3+x,{x," + order + "}]",
                {{"x", point}, {"y", "(" + std::string{point} + ")^3+(" + point + ")"}});
    }
    for (const auto n : {1, 2, 3, 4}) {
        const auto order = std::to_string(n);
        for (const auto point : {"1/3", "2", "-2", "1/2+I/3"}) {
            const auto image = "(" + std::string{point} + ")^3";
            checkCurve("inverseD[x^3,{x," + order + "}]",
                std::string{point == std::string{"1/2+I/3"} ? "D[z^(1/3),{z," : "D[cbrt[z],{z,"}
                    + order + "}]", {{"x", point}, {"z", image}});
            checkCurve("inverseD[exp[x],{x," + order + "}]",
                "D[log[z],{z," + order + "}]", {{"x", point}, {"z", "exp[" + std::string{point} + "]"}});
            checkCurve("inverseD[1/x,{x," + order + "}]",
                "D[1/z,{z," + order + "}]", {{"x", point}, {"z", "1/(" + std::string{point} + ")"}});
        }
        for (const auto point : {"1", "2", "-1", "-2"})
            checkCurve("parametricD[{t^2,t^3},{t," + order + "}]",
                std::string{point[0] == '-' ? "-" : ""} + "D[z^(3/2),{z," + order + "}]",
                {{"t", point}, {"z", "(" + std::string{point} + ")^2"}});
    }
    for (const auto unit : {mathematics::AngleUnit::Radian, mathematics::AngleUnit::Degree,
            mathematics::AngleUnit::Gradian}) {
        checkCurve("implicitD[sin[y]==x,y,x]", "D[asin[x],x]",
            {{"x", "1/2"}, {"y", unit == mathematics::AngleUnit::Radian ? "Pi/6"
                : unit == mathematics::AngleUnit::Degree ? "30" : "100/3"}}, unit);
        checkCurve("inverseD[sin[x],x]", "D[asin[z],z]",
            {{"x", unit == mathematics::AngleUnit::Radian ? "Pi/6"
                : unit == mathematics::AngleUnit::Degree ? "30" : "100/3"}, {"z", "1/2"}}, unit);
        checkCurve("inverseD[sin[x Rad],x]", "1/cos[Pi/6 Rad]", {{"x", "Pi/6"}}, unit);
        checkCurve("parametricD[{cos[t],sin[t]},{t,2}]", "D[sqrt[1-z^2],{z,2}]",
            {{"t", unit == mathematics::AngleUnit::Radian ? "Pi/6"
                : unit == mathematics::AngleUnit::Degree ? "30" : "100/3"}, {"z", "sqrt[3]/2"}}, unit);
    }
    for (const auto n : {1, 2, 3}) {
        const auto order = std::to_string(n);
        checkCurve("implicitD[exp[y]==x,y,{x," + order + "}]", "D[log[x],{x," + order + "}]",
            {{"x", "2"}, {"y", "log[2]"}});
        checkCurve("inverseD[log[x],{x," + order + "}]", "D[exp[z],{z," + order + "}]",
            {{"x", "2"}, {"z", "log[2]"}});
        checkCurve("parametricD[{log[t],t^2},{t," + order + "}]", "D[exp[2z],{z," + order + "}]",
            {{"t", "2"}, {"z", "log[2]"}});
    }
    checkCurve("implicitD[y+sin[y]==x,y,{x,2}]", "sin[y]/(1+cos[y])^3",
        {{"x", "Pi/2+1"}, {"y", "Pi/2"}});
    checkCurve("implicitD[y==x^2,y,{x,0}]", "x^2", {{"x", "2"}, {"y", "4"}});
    checkCurve("inverseD[x^2,{x,0}]", "x", {{"x", "-2"}});
    checkCurve("parametricD[{t^2,t^3},{t,0}]", "t^3", {{"t", "-2"}});
    checkCurve("inverseD[x^2,x,x==2]", "1/4", {{"x", "2"}});
    checkCurve("implicitD[abs[y]==x,y,x,And[x>0,y>0]]", "1", {{"x", "2"}, {"y", "2"}});
    {
        kernel::KernelSession session;
        const auto eval = [&](const std::string& source) { return formatting::formatExpr(session.evaluate(source)); };
        static_cast<void>(session.evaluate("x:=17"));
        static_cast<void>(session.evaluate("y:=23"));
        static_cast<void>(session.evaluate("t:=31"));
        const auto implicit = eval("implicitD[y==x^2,y,x]");
        tests.expect(implicit.find("x") != std::string::npos && implicit.find("y") != std::string::npos,
            "implicitD holds both assigned symbols");
        tests.expect(eval("inverseD[x^3,x]").find("x") != std::string::npos,
            "inverseD holds an assigned preimage");
        tests.expect(eval("parametricD[table[t^j,{j,{2,3}}],t]").find("t") != std::string::npos,
            "parametricD composes table and a held assigned parameter");
        tests.expectEqual(eval("{x,y,t}"), std::string{"{17, 23, 31}"}, "curve differentiation preserves session assignments");
        session.clearDefinitions();
        static_cast<void>(session.evaluate("circle:=x^2+y^2==1"));
        const auto fromSymbol = eval("implicitD[circle,y,x]");
        tests.expectEqual(fromSymbol, eval("implicitD[x^2+y^2==1,y,x]"),
            "implicitD materializes a stored symbolic equality");
        static_cast<void>(session.evaluate("x^2+y^2==1"));
        tests.expectEqual(eval("implicitD[%,y,x]"), fromSymbol,
            "implicitD resolves an explicit history snapshot");
        static_cast<void>(session.evaluate("curve[u]:={u^2,u^3}"));
        tests.expectEqual(eval("parametricD[curve[t],t]"), eval("parametricD[{t^2,t^3},t]"),
            "parametricD expands a user-defined coordinate function");
        static_cast<void>(session.evaluate("p:=implicitD[x^2+y^2==1,y,x]"));
        static_cast<void>(session.evaluate("x:=3/5"));
        static_cast<void>(session.evaluate("y:=4/5"));
        tests.expectEqual(eval("p"), std::string{"-3/4"}, "stored implicit slope selects a regular exact point");
        static_cast<void>(session.evaluate("x:=1"));
        static_cast<void>(session.evaluate("y:=0"));
        tests.expectEqual(eval("p"), std::string{"Indeterminate"}, "implicit vertical tangent is not assigned a finite slope");
        session.clearDefinitions();
        static_cast<void>(session.evaluate("p:=inverseD[1/x,{x,2}]"));
        static_cast<void>(session.evaluate("x:=0"));
        tests.expectEqual(eval("p"), std::string{"Indeterminate"}, "inverse derivative retains a source hole after cancellation");
        session.clearDefinitions();
        static_cast<void>(session.evaluate("p:=parametricD[{t^3,t^3},t]"));
        static_cast<void>(session.evaluate("t:=0"));
        tests.expectEqual(eval("p"), std::string{"Indeterminate"}, "parametric slope retains a stationary parameter exclusion");
        session.clearDefinitions();
        tests.expectEqual(eval("inverseD[3*x+1,{x,1000000}]"), std::string{"0"}, "inverse high order stops at exact zero");
        tests.expectEqual(eval("parametricD[{t,t+1},{t,1000000}]"), std::string{"0"}, "parametric high order stops at exact zero");
        tests.expectEqual(eval("inverseD[zeros[0,3],x]"), std::string{"reshape[{}, {0, 3}]"}, "empty inverse-derivative arrays keep their axes");
        const auto ragged = session.evaluate("inverseD[{{x^2},{exp[x],x^3}},x]");
        tests.expect(ragged.isList() && ragged.asList().elements.size() == 2,
            "inverse derivatives preserve ragged independent-function arrays");
        const auto partial = eval("inverseD[{x^2,7},x]");
        tests.expect(partial.find("cases[") != std::string::npos && partial.find("inverseD[") != std::string::npos
            && !session.diagnostics().empty(), "one unsupported inverse leaf does not discard successful leaves");
        tests.expect(eval("implicitD[x,y,x]").find("implicitD[") != std::string::npos
            && !session.diagnostics().empty(), "a relation with identically zero F_y stays held");
        tests.expect(eval("parametricD[{1,t},t]").find("parametricD[") != std::string::npos
            && !session.diagnostics().empty(), "a vertical parametrization stays held");
        tests.expectEqual(eval("D[inverseD[exp[x],x],x]"), eval("D[1/exp[x],x]"),
            "curve derivatives materialize inside independent D");
        for (const std::string source : {"implicitD[x+y,x,x]", "inverseD[x,{x,-1}]", "inverseD[x,{x,1/2}]",
                "parametricD[{t},t]", "parametricD[{{t,t^2},t},t]", "implicitD[y^2,7,x]"})
            tests.expectThrows<error::CalcError>([&] { static_cast<void>(session.evaluate(source)); },
                "invalid curve derivative specification is rejected: " + source);
        tests.expectEqual(eval("2+2"), std::string{"4"}, "invalid curve requests leave the session usable");
    }
    {
        kernel::KernelSession bounded;
        auto limits = bounded.evaluationLimits();
        limits.maxEvaluationSteps = 200;
        bounded.setEvaluationLimits(limits);
        try {
            static_cast<void>(bounded.evaluate("implicitD[x^2+y^2==1,y,{x,1000000}]"));
            tests.expect(false, "curve recurrence respects the shared work budget");
        } catch (const error::CalcError& failure) {
            tests.expect(failure.type() == error::CalcErrorType::ResourceLimit,
                "curve recurrence respects the shared work budget");
        }
        tests.expectEqual(formatting::formatExpr(bounded.evaluate("2+2")), std::string{"4"},
            "stopped curve differentiation leaves the session usable");
    }
}

} // namespace mmcal::tests
