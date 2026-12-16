// Regression tests for test main.
#include "approximation/approximation_tests.hpp"
#include "approximation/certified_constants_tests.hpp"
#include "approximation/certified_complex_transcendental_tests.hpp"
#include "approximation/certified_sqrt_tests.hpp"
#include "approximation/certified_transcendental_tests.hpp"
#include "approximation/real_interval_tests.hpp"
#include "error/error_message_tests.hpp"
#include "builtins/linear_algebra_tests.hpp"
#include "builtins/numerical_calculus_tests.hpp"
#include "builtins/aggregate_array_elementary_tests.hpp"
#include "builtins/statistics_tests.hpp"
#include "builtins/combinatorics_signal_tests.hpp"
#include "builtins/special_function_extension_tests.hpp"
#include "builtins/random_function_tests.hpp"
#include "builtins/history_diagnostic_tests.hpp"
#include "builtins/session_approximation_tests.hpp"
#include "builtins/integration_tests.hpp"
#include "builtins/advanced_integration_tests.hpp"
#include "builtins/calculus_knowledge_tests.hpp"
#include "evaluation/builtin_registry_tests.hpp"
#include "evaluation/environment_tests.hpp"
#include "evaluation/user_function_registry_tests.hpp"
#include "evaluation/evaluator_tests.hpp"
#include "expression/expr_tests.hpp"
#include "numeric/big_int_tests.hpp"
#include "numeric/big_float_tests.hpp"
#include "numeric/decimal_approximation_tests.hpp"
#include "numeric/big_uint_tests.hpp"
#include "numeric/integer_algorithms_tests.hpp"
#include "numeric/number_tests.hpp"
#include "numeric/rational_tests.hpp"
#include "numeric/real_number_tests.hpp"
#include "kernel/kernel_session_tests.hpp"
#include "geometry/geometry_session_tests.hpp"
#include "engine/circle_constraint_solver_tests.hpp"
#include "engine/geometry_service_tests.hpp"
#include "engine/export_service_tests.hpp"
#include "mathematics/math_registry_tests.hpp"
#include "mathematics/definedness_tests.hpp"
#include "mathematics/value_facts_tests.hpp"
#include "mathematics/knowledge_context_tests.hpp"
#include "solver/solution_set_tests.hpp"
#include "plot/plot_analysis_tests.hpp"
#include "plot/plot_program_tests.hpp"
#include "plot/plot_sampling_tests.hpp"
#include "simplification/simplifier_tests.hpp"
#include "mathematics/exact_algebra_tests.hpp"
#include "mathematics/exact_trigonometry_tests.hpp"
#include "mathematics/exact_transcendental_tests.hpp"
#include "syntax/lexer_tests.hpp"
#include "syntax/lowerer_tests.hpp"
#include "syntax/parser_tests.hpp"
#include "symbols/symbol_registry_tests.hpp"
#include "symbols/symbol_table_tests.hpp"
#include "symbolic/differentiation_tests.hpp"
#include "symbolic/risch_core_tests.hpp"
#include "symbolic/series_tests.hpp"
#include "test_framework.hpp"

#include <algorithm>
#include <chrono>
#include <exception>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {

using mmcal::tests::TestRunner;
struct Suite final {
    std::string_view name;
    std::string_view group;
    void (*run)(TestRunner&);
    std::string_view family;
};

constexpr Suite suites[] = {
    {"BigUInt", "numeric", mmcal::tests::runBigUIntTests, ""},
    {"BigInt", "numeric", mmcal::tests::runBigIntTests, ""},
    {"BigFloat", "numeric", mmcal::tests::runBigFloatTests, ""},
    {"IntegerAlgorithm", "numeric", mmcal::tests::runIntegerAlgorithmTests, ""},
    {"DecimalApproximation", "numeric", mmcal::tests::runDecimalApproximationTests, ""},
    {"Rational", "numeric", mmcal::tests::runRationalTests, ""},
    {"RealNumber", "numeric", mmcal::tests::runRealNumberTests, ""},
    {"Number", "numeric", mmcal::tests::runNumberTests, ""},
    {"Approximation", "certification", mmcal::tests::runApproximationTests, ""},
    {"RealInterval", "certification", mmcal::tests::runRealIntervalTests, ""},
    {"CertifiedConstant", "certification", mmcal::tests::runCertifiedConstantTests, ""},
    {"CertifiedSqrt", "certification", mmcal::tests::runCertifiedSqrtTests, ""},
    {"CertifiedTranscendental", "certification", mmcal::tests::runCertifiedTranscendentalTests, ""},
    {"CertifiedComplexTranscendental", "certification", mmcal::tests::runCertifiedComplexTranscendentalTests, ""},
    {"SessionApproximation", "certification", mmcal::tests::runSessionApproximationTests, ""},
    {"Expr", "language", mmcal::tests::runExprTests, ""},
    {"SymbolTable", "language", mmcal::tests::runSymbolTableTests, ""},
    {"SymbolRegistry", "language", mmcal::tests::runSymbolRegistryTests, ""},
    {"Environment", "language", mmcal::tests::runEnvironmentTests, ""},
    {"UserFunctionRegistry", "language", mmcal::tests::runUserFunctionRegistryTests, ""},
    {"Evaluator", "language", mmcal::tests::runEvaluatorTests, ""},
    {"ErrorMessage", "language", mmcal::tests::runErrorMessageTests, ""},
    {"Lexer", "language", mmcal::tests::runLexerTests, ""},
    {"Parser", "language", mmcal::tests::runParserTests, ""},
    {"Lowerer", "language", mmcal::tests::runLowererTests, ""},
    {"LinearAlgebra", "algebra", mmcal::tests::runLinearAlgebraTests, ""},
    {"SolverFunctions", "algebra", mmcal::tests::runSolverFunctionsTests, "CalculusKnowledge"},
    {"SolverAlgebra", "algebra", mmcal::tests::runSolverAlgebraTests, "CalculusKnowledge"},
    {"MathRegistry", "algebra", mmcal::tests::runMathRegistryTests, ""},
    {"SolutionSet", "algebra", mmcal::tests::runSolutionSetTests, ""},
    {"ExactAlgebra", "algebra", mmcal::tests::runExactAlgebraTests, ""},
    {"ExactTrigonometry", "algebra", mmcal::tests::runExactTrigonometryTests, ""},
    {"ExactTranscendental", "algebra", mmcal::tests::runExactTranscendentalTests, ""},
    {"NumericalCalculus", "calculus", mmcal::tests::runNumericalCalculusTests, ""},
    {"Integration", "calculus", mmcal::tests::runIntegrationTests, ""},
    {"IntegrationLogConnection", "calculus", mmcal::tests::runIntegrationLogConnectionTests, "AdvancedIntegration"},
    {"IntegrationMixedCoefficients", "calculus", mmcal::tests::runIntegrationMixedCoefficientsTests, "AdvancedIntegration"},
    {"IntegrationDomainAudit", "calculus", mmcal::tests::runIntegrationDomainAuditTests, "AdvancedIntegration"},
    {"IntegrationCertificates", "calculus", mmcal::tests::runIntegrationCertificatesTests, "AdvancedIntegration"},
    {"IntegrationStructure", "calculus", mmcal::tests::runIntegrationStructureTests, "AdvancedIntegration"},
    {"IntegrationSubstitution", "calculus", mmcal::tests::runIntegrationSubstitutionTests, "AdvancedIntegration"},
    {"IntegrationExtensions", "calculus", mmcal::tests::runIntegrationExtensionsTests, "AdvancedIntegration"},
    {"IntegrationVerification", "calculus", mmcal::tests::runIntegrationVerificationTests, "AdvancedIntegration"},
    {"CalculusApplications", "calculus", mmcal::tests::runCalculusApplicationsTests, "CalculusKnowledge"},
    {"CalculusProof", "calculus", mmcal::tests::runCalculusProofTests, "CalculusKnowledge"},
    {"CalculusLimits", "calculus", mmcal::tests::runCalculusLimitsTests, "CalculusKnowledge"},
    {"CalculusComposition", "calculus", mmcal::tests::runCalculusCompositionTests, "CalculusKnowledge"},
    {"CalculusPiecewiseDerivatives", "calculus", mmcal::tests::runCalculusPiecewiseDerivativesTests, "CalculusKnowledge"},
    {"CalculusRealDerivatives", "calculus", mmcal::tests::runCalculusRealDerivativesTests, "CalculusKnowledge"},
    {"IntegrationImproper", "calculus", mmcal::tests::runIntegrationImproperTests, "CalculusKnowledge"},
    {"CalculusHigherDerivatives", "calculus", mmcal::tests::runCalculusHigherDerivativesTests, "CalculusKnowledge"},
    {"Differentiation", "calculus", mmcal::tests::runDifferentiationTests, ""},
    {"RischCore", "calculus", mmcal::tests::runRischCoreTests, ""},
    {"Series", "calculus", mmcal::tests::runSeriesTests, ""},
    {"AggregateArrayElementary", "functions", mmcal::tests::runAggregateArrayElementaryTests, ""},
    {"Statistics", "functions", mmcal::tests::runStatisticsTests, ""},
    {"CombinatoricsSignal", "functions", mmcal::tests::runCombinatoricsSignalTests, ""},
    {"SpecialFunctionExtension", "functions", mmcal::tests::runSpecialFunctionExtensionTests, ""},
    {"RandomFunction", "functions", mmcal::tests::runRandomFunctionTests, ""},
    {"Definedness", "semantics", mmcal::tests::runDefinednessTests, ""},
    {"ValueFacts", "semantics", mmcal::tests::runValueFactsTests, ""},
    {"KnowledgeContext", "semantics", mmcal::tests::runKnowledgeContextTests, ""},
    {"Simplifier", "semantics", mmcal::tests::runSimplifierTests, ""},
    {"HistoryDiagnostic", "session", mmcal::tests::runHistoryDiagnosticTests, ""},
    {"BuiltinRegistry", "session", mmcal::tests::runBuiltinRegistryTests, ""},
    {"KernelSession", "session", mmcal::tests::runKernelSessionTests, ""},
    {"PlotAnalysis", "geometry", mmcal::tests::runPlotAnalysisTests, ""},
    {"PlotProgram", "geometry", mmcal::tests::runPlotProgramTests, ""},
    {"PlotSampling", "geometry", mmcal::tests::runPlotSamplingTests, ""},
    {"GeometrySession", "geometry", mmcal::tests::runGeometrySessionTests, ""},
    {"CircleConstraintSolver", "geometry", mmcal::tests::runCircleConstraintSolverTests, ""},
    {"GeometryService", "geometry", mmcal::tests::runGeometryServiceTests, ""},
    {"ExportService", "geometry", mmcal::tests::runExportServiceTests, ""},
};

bool selected(const Suite& suite, const std::vector<std::string_view>& names,
              const std::vector<std::string_view>& groups) {
    const auto contains = [](const auto& values, std::string_view value) {
        return std::find(values.begin(), values.end(), value) != values.end();
    };
    return (names.empty() && groups.empty()) || contains(names, suite.name)
        || (!suite.family.empty() && contains(names, suite.family)) || contains(groups, suite.group);
}

} // namespace

int main(int argc, char* argv[]) {
    try {
        bool timings = false;
        bool list = false;
        std::vector<std::string_view> names, groups;
        for (int i = 1; i < argc; ++i) {
            const std::string_view argument = argv[i];
            if (argument == "--timings") { timings = true; continue; }
            if (argument == "--list" || argument == "--list-suites") { list = true; continue; }
            if (argument == "--help") {
                std::cout << "Usage: mmCal.Tests [--group NAME] [--suite NAME] [--list] [--timings]\n"
                    << "Repeated selectors form a union; each suite runs once. No selectors runs all suites.\n"
                    << "Use --list to inspect groups and suites without running tests.\n"
                    << "Family aliases: AdvancedIntegration, CalculusKnowledge.\n";
                return 0;
            }
            const auto option = [&](std::string_view flag, auto& values) {
                std::string_view value;
                if (argument == flag) {
                    if (i + 1 < argc) value = argv[++i];
                } else if (argument.starts_with(flag) && argument.size() > flag.size()
                           && argument[flag.size()] == '=') {
                    value = argument.substr(flag.size() + 1);
                } else {
                    return false;
                }
                if (value.empty() || value.starts_with("--"))
                    throw std::invalid_argument(std::string{flag} + " requires a name");
                values.push_back(value);
                return true;
            };
            if (option("--suite", names) || option("--group", groups)) continue;
            std::cerr << "Unknown argument: " << argument << '\n';
            return 2;
        }
        for (const auto name : names) {
            if (std::none_of(std::begin(suites), std::end(suites), [&](const Suite& suite) {
                return name == suite.name || (!suite.family.empty() && name == suite.family);
            })) {
                std::cerr << "Unknown test suite: " << name << '\n';
                return 2;
            }
        }
        for (const auto group : groups) {
            if (std::none_of(std::begin(suites), std::end(suites), [&](const Suite& suite) {
                return group == suite.group;
            })) {
                std::cerr << "Unknown test group: " << group << '\n';
                return 2;
            }
        }
        if (list) {
            std::cout << "group\tsuite\n";
            for (const auto& suite : suites)
                if (selected(suite, names, groups))
                    std::cout << suite.group << '\t' << suite.name << '\n';
            return 0;
        }

        TestRunner tests;
        for (const auto& suite : suites) {
            if (!selected(suite, names, groups)) continue;
            const auto started = std::chrono::steady_clock::now();
            suite.run(tests);
            if (timings) {
                const auto elapsed = std::chrono::duration<double, std::milli>(
                    std::chrono::steady_clock::now() - started).count();
                std::cout << "[TIMING] " << suite.name << ": " << elapsed << " ms\n";
            }
        }
        return tests.result();
    }
    catch (const std::exception& error) {
        std::cerr << "Fatal error while running tests: " << error.what() << '\n';
        return 2;
    }
}
