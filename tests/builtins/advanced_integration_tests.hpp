#pragma once

namespace mmcal::tests {
class TestRunner;
void runIntegrationLogConnectionTests(TestRunner& tests);
void runIntegrationMixedCoefficientsTests(TestRunner& tests);
void runIntegrationDomainAuditTests(TestRunner& tests);
void runIntegrationCertificatesTests(TestRunner& tests);
void runIntegrationStructureTests(TestRunner& tests);
void runIntegrationSubstitutionTests(TestRunner& tests);
void runIntegrationExtensionsTests(TestRunner& tests);
void runIntegrationVerificationTests(TestRunner& tests);
// Compatibility entry point for the complete regression family.
void runAdvancedIntegrationTests(TestRunner& tests);
} // namespace mmcal::tests
