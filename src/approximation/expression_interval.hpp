#pragma once

#include "approximation_context.hpp"
#include "certified_evaluator.hpp"
#include "complex_interval.hpp"
#include "expression/expr.hpp"
#include "real_interval.hpp"

#include <cstddef>
#include <optional>
#include <span>

namespace mmcal::approximation {

// DecimalApproximationの既存保証区間も失わず、任意Exprを複素区間へ持ち上げる。
[[nodiscard]] std::optional<ComplexInterval> encloseComplexExpression(
    const expression::Expr& expression,
    std::size_t precisionBits,
    const CertifiedEvaluator& certified,
    CertifiedEvaluator::EnclosureKind enclosureKind = CertifiedEvaluator::EnclosureKind::Certified);

// certified区間を要求有効桁へ一意に丸められる場合だけExpr化する。
// exact pointはN[exact,p]と同じ最小表記を維持する。
[[nodiscard]] std::optional<expression::Expr> decimalExpression(
    const RealInterval& value,
    std::size_t significantDigits);
[[nodiscard]] std::optional<expression::Expr> decimalExpression(
    const ComplexInterval& value,
    std::size_t significantDigits);

// CertifiedEnclosure / InformationEnclosureをNと同じ有効桁規則で近似値へ落とす。
// held構文内の明示Nなど，通常Evaluatorを通らないcertified consumerからも同じ
// precision provenance / whole-complex gateを再利用する。
// Exact inputs can be refined until the requested digits agree.
[[nodiscard]] std::optional<expression::Expr> finalizeExactInputApproximation(
    const CertifiedValue& certified,
    std::size_t significantDigits);

[[nodiscard]] std::optional<expression::Expr> finalizeCertifiedApproximation(
    const CertifiedValue& certified,
    const CertifiedValue& information,
    std::size_t significantDigits);

// diff/nintegrate等，pを小数部桁数として定義している既存API向け。
// InformationEnclosureは保持するが，Nの有効桁表示規則へは変更しない。
[[nodiscard]] std::optional<expression::Expr> finalizeCertifiedApproximationFixed(
    const CertifiedValue& certified,
    const CertifiedValue& information,
    std::size_t fractionalDigits);

// 既存Approximationを含む入力から、最も低い要求桁をbackend精度として推定する。
[[nodiscard]] std::optional<ApproximationContext> inferredApproximationContext(
    std::span<const expression::Expr> expressions);

// 既存DecimalApproximationを含む任意のcertified対応scalar式を，
// CertifiedEnclosure / InformationEnclosureの両方で評価する。
// 対応外函数，情報区間ではbranch/domainを安全に確定できない式はnullopt。
[[nodiscard]] std::optional<expression::Expr> evaluateApproximateExpression(
    const expression::Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles);

// scalar四則演算で，保存済みapproximationとcertified対応exact式を接続する。
// Verified入力は保存済み区間だけを使い，返値のVerified provenanceを維持する。
[[nodiscard]] std::optional<expression::Expr> evaluateApproximateArithmetic(
    const expression::Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles);

// 完成した返値のscalar／Array／List成分を四則の共通経路で最終化する。
// 未評価のscalar式は数値部分だけを処理し，held引数の意味論を保持する。
[[nodiscard]] expression::Expr materializeApproximateArithmetic(
    const expression::Expr& expression,
    const evaluation::BuiltinRegistry& builtins,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angles);

// DecimalApproximation / ComplexDecimalApproximationを含むscalar四則演算。
// exact Numberはpoint intervalとして混在できる。入力approximationが一つもない場合や，
// scalar数値以外を含む場合はnulloptを返し，通常のexact/symbolic経路へ委ねる。
[[nodiscard]] std::optional<expression::Expr> addApproximateScalars(
    std::span<const expression::Expr> expressions);
[[nodiscard]] std::optional<expression::Expr> subtractApproximateScalars(
    const expression::Expr& lhs,
    const expression::Expr& rhs);
[[nodiscard]] std::optional<expression::Expr> multiplyApproximateScalars(
    std::span<const expression::Expr> expressions);
[[nodiscard]] std::optional<expression::Expr> divideApproximateScalars(
    const expression::Expr& lhs,
    const expression::Expr& rhs);
[[nodiscard]] std::optional<expression::Expr> negateApproximateScalar(
    const expression::Expr& value);

[[nodiscard]] std::size_t nextGuardDigits(std::size_t current);

} // namespace mmcal::approximation
