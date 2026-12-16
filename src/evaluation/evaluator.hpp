#pragma once

#include "builtin_registry.hpp"
#include "approximation/approximation_context.hpp"
#include "builtins/signal_processing.hpp"
#include "environment.hpp"
#include "evaluation_context.hpp"
#include "evaluation_budget.hpp"
#include "expression/origin_map.hpp"
#include "user_function_registry.hpp"
#include "symbols/symbol_registry.hpp"
#include "mathematics/angle.hpp"
#include "mathematics/math_registry.hpp"
#include "random/random_engine.hpp"

#include <cstddef>
#include <functional>
#include <optional>
#include <string_view>
#include <span>
#include <vector>

namespace mmcal::evaluation {

// 不変な式を入力とし、明示的な評価スタック上で簡約済みの新しい式を返す評価器。
class Evaluator final {
public:
    explicit Evaluator(
        Environment& environment,
        const BuiltinRegistry& registry = defaultBuiltinRegistry(),
        UserFunctionRegistry* userFunctions = nullptr,
        const symbols::SymbolRegistry& symbolRegistry = symbols::defaultSymbolRegistry(),
        const mathematics::MathRegistry& mathematics = mathematics::defaultMathRegistry(),
        const mathematics::AngleSemantics& angleSemantics = mathematics::defaultAngleSemantics());

    [[nodiscard]] expression::Expr evaluate(const expression::Expr& expression);
    [[nodiscard]] expression::Expr evaluate(
        const expression::Expr& expression,
        const expression::OriginMap& origins);
    [[nodiscard]] expression::Expr evaluate(
        const expression::Expr& expression,
        const expression::OriginMap& origins,
        EvaluationContext context);
    // 描画変数を保護し，保持された計算要求だけを具体化する。外側の約分は行わない。
    [[nodiscard]] expression::Expr preparePlotExpression(
        const expression::Expr& expression,
        const expression::Symbol& variable);

    void setDepthLimit(std::size_t limit);
    [[nodiscard]] std::size_t depthLimit() const noexcept;
    void setEvaluationLimits(EvaluationLimits limits);
    [[nodiscard]] const EvaluationLimits& evaluationLimits() const noexcept;
    void reseedRandomFromEntropy();

private:
    struct ActiveFunctionCall final {
        expression::Symbol name;
        std::vector<expression::Expr> arguments;

        [[nodiscard]] bool operator==(const ActiveFunctionCall&) const = default;
    };

    using BinderName = std::pair<expression::Symbol, expression::Symbol>;
    struct PreparedBinder final {
        expression::Expr expression;
        std::vector<BinderName> names;
    };
    [[nodiscard]] std::optional<PreparedBinder> prepareUserFunctionBinder(
        const expression::Expr& source, BuiltinId id) const;
    void restoreUserFunctionBinderNames(expression::Expr& value, std::span<const BinderName> names) const;

    struct ActiveUserFunctionFrame final {
        ActiveFunctionCall call;
        const UserFunctionDefinition* definition = nullptr;
        std::optional<source::SourceReference> callOrigin;
        std::vector<BinderName> heldBinderNames;
    };

    Environment& environment_;
    const BuiltinRegistry& registry_;
    UserFunctionRegistry* userFunctions_ = nullptr;
    const symbols::SymbolRegistry& symbolRegistry_;
    const mathematics::MathRegistry& mathematics_;
    std::reference_wrapper<const mathematics::AngleSemantics> angleSemantics_;
    random::RandomEngine randomEngine_;
    builtins::FourierTransformCache fourierTransformCache_;
    const expression::OriginMap* origins_ = nullptr;
    const EvaluationContext* context_ = nullptr;
    EvaluationLimits limits_{};
    std::vector<expression::Symbol> resolvingSymbols_;
    std::vector<ActiveUserFunctionFrame> activeUserFunctions_;
    std::vector<std::size_t> replayedInputs_;
    // 外側のsymbolic binderを内側frontendの先行materializeから保護する。
    // Environmentそのものを書き換えず，この評価器の再入時だけ自由記号として扱う。
    struct HeldSymbolProtection final {
        expression::Symbol symbol;
        std::size_t localDepth = 0;
    };
    std::vector<HeldSymbolProtection> materializationProtectedSymbols_;
    // Dへ渡す有限和は，小さい確定区間を先に展開して可除特異点の分岐を避ける。
    bool preferExplicitFiniteSums_ = false;
    bool preparingPlotExpression_ = false;
    // 逆行列の特異点条件は成分の微分で消え得るため，D全体の結果へ付け直す。
    std::vector<expression::Expr>* derivativeDomainConditions_ = nullptr;
    std::size_t activeEvaluationDepth_ = 0;
    [[nodiscard]] bool isMaterializationProtected(
        const expression::Symbol& symbol) const noexcept;
    // N[...] の評価中だけ有効な要求精度スタック。
    // 外側のexact評価規則は変えず、FFT等のprecision-aware builtinだけがこの情報を参照する。
    std::vector<approximation::ApproximationContext> approximationContexts_;

    [[nodiscard]] expression::Expr evaluateMachine(
        const expression::Expr& expression,
        const expression::OriginMap* origins,
        const EvaluationContext* context,
        const mathematics::AngleSemantics* plotAngles = nullptr);

    [[nodiscard]] expression::Expr dispatchBuiltin(
        const BuiltinDefinition& definition,
        const expression::CallExpr& call,
        std::span<const expression::Expr> arguments);
    [[nodiscard]] expression::Expr evaluateSet(
        std::span<const expression::Expr> arguments);
    [[nodiscard]] expression::Expr evaluateSetDelayed(
        const expression::CallExpr& call,
        std::span<const expression::Expr> arguments);
    [[nodiscard]] expression::Expr evaluateHistory(
        std::span<const expression::Expr> arguments);
    [[nodiscard]] std::size_t inputHistoryNumber(const expression::Expr& index) const;
    [[nodiscard]] expression::Expr evaluateOutputHistory(const expression::Expr& index) const;
    [[nodiscard]] expression::Expr resolveHeldHistoryReferences(
        const expression::Expr& expression);
    [[nodiscard]] expression::Expr materializeSafeHeldFrontends(
        const expression::Expr& expression, bool evaluateCalculus = true,
        bool preserveIntegralForDerivative = false);
    [[nodiscard]] expression::Expr materializeSafeHeldFrontends(
        const expression::Expr& expression,
        std::span<const expression::Symbol> protectedSymbols,
        bool evaluateCalculus = true, bool preserveIntegralForDerivative = false);
    [[nodiscard]] expression::Expr evaluateBraceCalculus(
        const expression::Expr& value, const expression::CallExpr& call,
        std::span<const expression::Expr> arguments);
    [[nodiscard]] expression::Expr evaluateDefinitions() const;
    [[nodiscard]] expression::Expr evaluateUndefine(std::span<const expression::Expr> arguments);
    void emitWarning(std::string_view code, std::string message);
    void emitInfo(std::string_view code, std::string message,
        std::optional<expression::Expr> previousExpression = std::nullopt);
    [[nodiscard]] expression::Expr finalizeNumericalApproximation(
        const expression::Expr& value,
        std::size_t precisionDigits,
        bool warnOnFailure = true);
    [[nodiscard]] const approximation::ApproximationContext* currentApproximationContext() const noexcept;
    [[nodiscard]] std::optional<source::SourceReference> originOf(
        const expression::Expr& expression) const;
};

} // namespace mmcal::evaluation
