#pragma once

namespace mmcal::tests {
class TestRunner;
void runCalculusApplicationsTests(TestRunner& tests);
void runCalculusProofTests(TestRunner& tests);
void runCalculusLimitsTests(TestRunner& tests);
void runCalculusCompositionTests(TestRunner& tests);
void runCalculusPiecewiseDerivativesTests(TestRunner& tests);
void runCalculusRealDerivativesTests(TestRunner& tests);
void runIntegrationImproperTests(TestRunner& tests);
void runSolverFunctionsTests(TestRunner& tests);
void runCalculusHigherDerivativesTests(TestRunner& tests);
void runSolverAlgebraTests(TestRunner& tests);
// Compatibility entry point for the complete regression family.
void runCalculusKnowledgeTests(TestRunner& tests);
} // namespace mmcal::tests
