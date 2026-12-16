// 非再帰タスクスタック式評価器
#include "evaluator.hpp"

#include "expression/array_utils.hpp"
#include "formatting/expr_formatter.hpp"

#include "approximation/approximation_context.hpp"
#include "approximation/certification_error.hpp"
#include "approximation/certified_evaluator.hpp"
#include "approximation/expression_interval.hpp"
#include "builtins/names.hpp"
#include "builtins/iteration.hpp"
#include "error/error_message.hpp"
#include "evaluation/iterator_spec.hpp"
#include "evaluation/binder_scope.hpp"
#include "mathematics/exact_trigonometry.hpp"
#include "numeric/complex_decimal_approximation.hpp"
#include "numeric/decimal_approximation.hpp"
#include "numeric/approximation_quality.hpp"
#include "numeric/integer_algorithms.hpp"
#include "simplification/simplifier.hpp"
#include "simplification/expression_cost.hpp"
#include "solver/solution_set.hpp"
#include "symbolic/algebraic_expression.hpp"
#include "symbolic/series.hpp"
#include "symbolic/finite_sum_product.hpp"
#include "symbolic/substitution.hpp"
#include "expression/exact_value.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <system_error>
#include <utility>
#include <variant>
#include <vector>

namespace mmcal::evaluation {
namespace {

std::optional<mathematics::AngleUnit> requestedPlotAngle(
    const expression::CallExpr& call, BuiltinId id, const BuiltinRegistry& builtins) {
    if (id != BuiltinId::Plot && id != BuiltinId::ParametricPlot && id != BuiltinId::ListPlot)
        return std::nullopt;
    if (call.plotAngleUnit) return call.plotAngleUnit;
    std::optional<mathematics::AngleUnit> requested;
    for (std::size_t i = id == BuiltinId::ListPlot ? 1 : 2; i < call.arguments.size(); ++i) {
        const auto& option = call.arguments[i];
        if (!builtins.isCallTo(option, BuiltinId::Rule)) continue;
        const auto& rule = option.asCall().arguments;
        if (rule.size() != 2 || !rule[0].isSymbol() || rule[0].asSymbol().view() != "AngleUnit")
            continue;
        if (requested)
            error::throwCalcError(error::CalcErrorType::Domain, "Duplicate option 'AngleUnit'");
        if (rule[1].isSymbol())
            requested = mathematics::AngleSemantics::parseUnit(rule[1].asSymbol().view());
        if (!requested)
            error::throwCalcError(error::CalcErrorType::Type, "AngleUnit expects Rad, Deg or Grad");
    }
    return requested;
}

struct EvaluateTask final {
    expression::Expr expression;
    const expression::OriginMap* origins = nullptr;
    std::size_t depth = 1;
};

struct PushResultTask final {
    expression::Expr expression;
};

struct FinishSymbolTask final {
    expression::Symbol symbol;
};

struct BuildArrayTask final {
    expression::Expr sourceExpression;
    std::vector<std::size_t> expressionIndices;
    const expression::OriginMap* origins = nullptr;
};

struct BuildListTask final {
    expression::Expr sourceExpression;
    std::size_t elementCount = 0;
    const expression::OriginMap* origins = nullptr;
};

struct DispatchBuiltinTask final {
    expression::Expr expression;
    const BuiltinDefinition* definition = nullptr;
    const expression::OriginMap* origins = nullptr;
    std::size_t depth = 1;
};

struct IfConditionTask final {
    expression::Expr expression;
    const expression::OriginMap* origins = nullptr;
    std::size_t childDepth = 1;
};

struct CasesConditionTask final {
    expression::Expr expression;
    std::size_t branchIndex = 0;
    const expression::OriginMap* origins = nullptr;
    std::size_t childDepth = 1;
};

struct EnterUserFunctionTask final {
    expression::Expr expression;
    const UserFunctionDefinition* definition = nullptr;
    const expression::OriginMap* origins = nullptr;
    std::size_t childDepth = 1;
};

struct FinishUserFunctionTask final {};
struct RestoreBinderNamesTask final {
    std::vector<std::pair<expression::Symbol, expression::Symbol>> renamings;
    std::optional<source::SourceReference> origin;
};
struct FinishInputReplayTask final {};

struct EvaluateAtSelectorsTask final {
    expression::Expr expression;
    const expression::OriginMap* origins;
    std::size_t depth;
};

struct BeginLocalScopeTask final {
    expression::Symbol symbol;
    expression::Expr value;
    EvaluateTask body;
    std::optional<source::SourceReference> origin;
    std::size_t index;
};

struct EndLocalScopeTask final {
    expression::Symbol symbol;
    expression::Expr value;
    std::optional<source::SourceReference> origin;
    std::size_t index;
};

struct MapEntryTask final {
    EvaluateTask call;
    std::vector<std::size_t> path;
    std::optional<source::SourceReference> origin;
};

struct FinishTableSequenceTask final {
    std::shared_ptr<const expression::OriginMap> origins;
};

struct EndMapEntryTask final {
    std::vector<std::size_t> path;
    std::optional<source::SourceReference> origin;
};

struct BuildTableTask final {
    std::size_t elementCount = 0;
};

// N[...] は第1引数を先にexact評価しない。precisionだけを確定してから子式を評価し、
// precision-aware builtinへ要求精度を伝播した後、最後に従来どおりcertified decimalへ落とす。
struct BeginNumericalApproximationTask final {
    expression::Expr expression;
    const expression::OriginMap* origins = nullptr;
    std::size_t childDepth = 1;
};

struct FinishNumericalApproximationTask final {
    std::size_t precisionDigits = approximation::ApproximationContext::defaultDecimalDigits;
    std::size_t warningCountBefore = 0;
};

using EvaluationTask = std::variant<
    EvaluateTask,
    PushResultTask,
    FinishSymbolTask,
    BuildArrayTask,
    BuildListTask,
    DispatchBuiltinTask,
    IfConditionTask,
    CasesConditionTask,
    EnterUserFunctionTask,
    FinishUserFunctionTask,
    RestoreBinderNamesTask,
    FinishInputReplayTask,
    EvaluateAtSelectorsTask,
    MapEntryTask,
    EndMapEntryTask,
    FinishTableSequenceTask,
    BeginLocalScopeTask,
    EndLocalScopeTask,
    BuildTableTask,
    BeginNumericalApproximationTask,
    FinishNumericalApproximationTask>;

struct TaskSource final {
    const expression::Expr* expression = nullptr;
    const expression::OriginMap* origins = nullptr;
};

template <class... Ts>
struct Overloaded : Ts... {
    using Ts::operator()...;
};
template <class... Ts>
Overloaded(Ts...) -> Overloaded<Ts...>;

[[nodiscard]] TaskSource taskSource(const EvaluationTask& task) noexcept {
    return std::visit(Overloaded{
        [](const EvaluateTask& value) noexcept {
            return TaskSource{&value.expression, value.origins};
        },
        [](const BuildArrayTask& value) noexcept {
            return TaskSource{&value.sourceExpression, value.origins};
        },
        [](const BuildListTask& value) noexcept {
            return TaskSource{&value.sourceExpression, value.origins};
        },
        [](const DispatchBuiltinTask& value) noexcept {
            return TaskSource{&value.expression, value.origins};
        },
        [](const IfConditionTask& value) noexcept {
            return TaskSource{&value.expression, value.origins};
        },
        [](const CasesConditionTask& value) noexcept {
            return TaskSource{&value.expression, value.origins};
        },
        [](const EnterUserFunctionTask& value) noexcept {
            return TaskSource{&value.expression, value.origins};
        },
        [](const BeginNumericalApproximationTask& value) noexcept {
            return TaskSource{&value.expression, value.origins};
        },
        [](const auto&) noexcept {
            return TaskSource{};
        }
    }, task);
}

[[nodiscard]] std::optional<source::SourceReference> findOrigin(
    const TaskSource& source) {
    if (!source.expression || !source.origins)
        return std::nullopt;
    return source.origins->find(*source.expression);
}

// {variable, lower, upper} 形式のiterator specではvariableだけを保持し、lower/upperは通常の評価規則へ通す。
// integrate/sum/product等のbinderで共用する。
void scheduleIteratorSpecArgument(
    std::vector<EvaluationTask>& tasks,
    const expression::Expr& argument,
    const expression::OriginMap* origins,
    std::size_t depth) {
    const expression::ArrayExpr* spec = rangeIteratorArray(argument);
    if (!spec) {
        tasks.emplace_back(PushResultTask{argument});
        return;
    }

    tasks.emplace_back(BuildArrayTask{argument, {1, 2}, origins});
    tasks.emplace_back(EvaluateTask{spec->element(2), origins, depth});
    tasks.emplace_back(EvaluateTask{spec->element(1), origins, depth});
}

// table iteratorではvariableだけを保持し，range引数または有限値列を呼出元で通常評価する。
void scheduleTableIteratorSpecArgument(
    std::vector<EvaluationTask>& tasks,
    const expression::Expr& argument,
    const expression::OriginMap* origins,
    std::size_t depth) {
    std::vector<expression::Expr> elements;
    if (const auto* spec = tableIteratorArray(argument))
        elements = spec->materialize();
    else if (argument.isList())
        elements = argument.asList().elements;
    if (elements.size() < 2 || elements.size() > 4 || !elements.front().isSymbol()) {
        tasks.emplace_back(PushResultTask{argument});
        return;
    }

    // 値列が評価後にArrayになっても，Symbolと混在するiteratorをdense Arrayへ
    // 強制しない。braceValueが通常rangeと値列を適切な構造へ正規化する。
    tasks.emplace_back(BuildListTask{argument, elements.size(), origins});
    for (std::size_t i = elements.size(); i-- > 1;)
        tasks.emplace_back(EvaluateTask{elements[i], origins, depth});
    tasks.emplace_back(PushResultTask{elements.front()});
}

[[nodiscard]] std::optional<std::vector<expression::Expr>> tableIteratorSequence(
    const expression::Expr& expression) {
    std::vector<expression::Expr> specs;

    if (expression.isArray()) {
        const expression::ArrayExpr& array = expression.asArray();
        if (array.rank() != 2 || array.shape[0] == 0 || array.shape[1] < 2 || array.shape[1] > 4)
            return std::nullopt;

        specs.reserve(array.shape[0]);
        for (std::size_t row = 0; row < array.shape[0]; ++row) {
            std::vector<expression::Expr> elements;
            elements.reserve(array.shape[1]);
            for (std::size_t column = 0; column < array.shape[1]; ++column)
                elements.push_back(array.element(row * array.shape[1] + column));
            expression::Expr spec = expression::Expr::array({array.shape[1]}, std::move(elements));
            if (!parseTableIteratorSpec(spec))
                return std::nullopt;
            specs.push_back(std::move(spec));
        }
        return specs;
    }

    if (!expression.isList() || expression.asList().elements.empty())
        return std::nullopt;

    specs.reserve(expression.asList().elements.size());
    for (const expression::Expr& element : expression.asList().elements) {
        if (!parseTableIteratorSpec(element))
            return std::nullopt;
        specs.push_back(element);
    }
    return specs;
}

[[nodiscard]] bool isFiniteAggregateIteratorCall(
    BuiltinId id,
    const expression::CallExpr& call) {
    if ((id != BuiltinId::Sum && id != BuiltinId::Product)
        || call.arguments.size() != 2)
        return false;
    return parseTableIteratorSpec(call.arguments[1]).has_value()
        || tableIteratorSequence(call.arguments[1]).has_value();
}

[[nodiscard]] bool exactIteratorBounds(
    const TableIteratorSpec& spec) {
    for (const expression::Expr& argument : spec.rangeArguments)
        if (!expression::exact::realRational(argument))
            return false;
    return true;
}

[[nodiscard]] bool smallExactIterator(const TableIteratorSpec& spec) {
    if (!exactIteratorBounds(spec) || spec.rangeArguments.empty())
        return false;
    const numeric::Rational one{numeric::BigInt{1}};
    const auto start = spec.rangeArguments.size() == 1 ? one
        : *expression::exact::realRational(spec.rangeArguments[0]);
    const auto end = *expression::exact::realRational(
        spec.rangeArguments[spec.rangeArguments.size() == 1 ? 0 : 1]);
    const auto step = spec.rangeArguments.size() == 3
        ? *expression::exact::realRational(spec.rangeArguments[2]) : one;
    if (step.isZero())
        return false;
    const auto distance = (end - start) / step;
    // 4096項を超える区間は閉形式を優先し，列の割当てを先行させない。
    return distance.numerator().isNegative()
        || distance.numerator() / distance.denominator() < numeric::BigInt{4096};
}

[[nodiscard]] expression::Expr finiteSumOfTable(
    expression::Expr table, const BuiltinRegistry& registry) {
    // 反復子の各項が配列なら外側の反復軸だけを畳む。
    // 通常のsum[配列]が持つ全成分のスカラー集計とは区別する。
    if (table.isList())
        error::throwCalcError(error::CalcErrorType::Type,
            "sum iterator requires scalar terms or rectangular arrays of one shape");
    if (table.isArray() && table.asArray().rank() > 1 && table.asArray().shape[0] != 0)
        return expression::Expr::call(registry.symbol(BuiltinId::Add),
            expression::braceChildren(table));
    return expression::Expr::call(registry.symbol(BuiltinId::Sum), {std::move(table)});
}

void scheduleMapCalls(std::vector<EvaluationTask>& tasks,
    const expression::Expr& value, const expression::Symbol& function,
    std::span<const expression::Expr> extraArguments,
    std::optional<std::size_t> level, std::vector<std::size_t>& path,
    std::size_t evaluationDepth, const expression::OriginMap* origins,
    const std::optional<source::SourceReference>& origin) {
    const auto depth = path.size();
    if (auto* budget = currentEvaluationBudget())
        budget->checkDepth(evaluationDepth + depth + 1);
    consumeEvaluationBudget(EvaluationResource::EvaluationStep);
    const bool container = value.isArray() || value.isList();
    if ((level && depth == *level) || (!level && !container)) {
        consumeEvaluationBudget(EvaluationResource::GeneratedNode, 2 + extraArguments.size());
        std::vector<expression::Expr> arguments{value};
        arguments.insert(arguments.end(), extraArguments.begin(), extraArguments.end());
        tasks.emplace_back(MapEntryTask{
            {expression::Expr::call(function, std::move(arguments)), origins, evaluationDepth + depth + 1},
            path, origin});
        return;
    }
    if (!container) {
        tasks.emplace_back(PushResultTask{value});
        return;
    } // 指定levelまで届かない短いragged枝は変更しない。
    if (value.isArray() && value.asArray().empty()) {
        // 空配列にはスカラーの末端成分がない。選択可能な行やブロックは最初の零次元の軸までに限られ，
        // それ以外では後続の形状を保つ。
        const auto& shape = value.asArray().shape;
        const auto zeroAxis = static_cast<std::size_t>(std::find(shape.begin(), shape.end(), 0) - shape.begin());
        if (!level || (*level > depth && *level - depth > zeroAxis)) {
            tasks.emplace_back(PushResultTask{value});
            return;
        }
    }
    auto children = expression::braceChildren(value);
    tasks.emplace_back(BuildTableTask{children.size()});
    path.push_back(0);
    for (std::size_t i = children.size(); i-- > 0;) {
        path.back() = i;
        scheduleMapCalls(tasks, children[i], function, extraArguments, level, path,
            evaluationDepth, origins, origin);
    }
    path.pop_back();
    // 各適用結果のrank/shapeが異なっても，評価後の一般braceとして保持する。
}

[[nodiscard]] std::vector<expression::Expr> takeResults(
    std::vector<expression::Expr>& results,
    std::size_t count) {
    if (results.size() < count)
        error::throwCalcError(
            error::CalcErrorType::Internal,
            "Evaluation result stack is inconsistent");

    const auto begin = results.end() - static_cast<std::ptrdiff_t>(count);
    std::vector<expression::Expr> values{begin, results.end()};
    results.erase(begin, results.end());
    return values;
}

[[nodiscard]] std::string arityMessage(const BuiltinDefinition& definition) {
    if (definition.minimumArguments == definition.maximumArguments)
        return std::string{definition.name()} + " expects "
            + std::to_string(definition.minimumArguments) + " argument(s)";
    if (definition.maximumArguments == BuiltinDefinition::unlimited)
        return std::string{definition.name()} + " expects at least "
            + std::to_string(definition.minimumArguments) + " argument(s)";

    return std::string{definition.name()} + " expects between "
        + std::to_string(definition.minimumArguments) + " and "
        + std::to_string(definition.maximumArguments) + " arguments";
}

[[nodiscard]] std::string userFunctionArityMessage(
    const UserFunctionRegistry& registry,
    const expression::Symbol& name,
    std::size_t actualArity) {
    const std::vector<std::size_t> available = registry.arities(name);
    std::string message = name.name() + " is not defined for "
        + std::to_string(actualArity) + " argument(s)";

    if (available.empty())
        return message;

    message += "; available arities: ";
    for (std::size_t i = 0; i < available.size(); ++i) {
        if (i != 0)
            message += ", ";
        message += std::to_string(available[i]);
    }

    return message;
}

struct HistoryIndex final {
    bool relative = false;
    std::size_t magnitude = 0;
};

[[nodiscard]] std::optional<HistoryIndex> historyIndexValue(
    const expression::Expr& expression) {
    if (!expression.isNumber() || !expression.asNumber().isReal()
        || !expression.asNumber().asReal().isInteger())
        return std::nullopt;

    const numeric::BigInt& value = expression.asNumber().asReal().asInteger();
    if (value.isZero())
        return std::nullopt;

    const auto magnitude = numeric::tryToUint64(value.abs());
    if (!magnitude || *magnitude > std::numeric_limits<std::size_t>::max())
        return std::nullopt;

    return HistoryIndex{value.isNegative(), static_cast<std::size_t>(*magnitude)};
}

[[nodiscard]] std::optional<std::size_t> positiveSizeValue(
    const expression::Expr& expression) {
    if (!expression.isNumber() || !expression.asNumber().isReal()
        || !expression.asNumber().asReal().isInteger())
        return std::nullopt;

    const numeric::BigInt& value = expression.asNumber().asReal().asInteger();
    if (value.isNegative() || value.isZero())
        return std::nullopt;

    const std::string text = value.toString();
    std::size_t result = 0;
    const auto conversion = std::from_chars(text.data(), text.data() + text.size(), result);
    if (conversion.ec != std::errc{} || conversion.ptr != text.data() + text.size())
        return std::nullopt;

    return result;
}

constexpr std::size_t maximumNumericalApproximationRefinements = 16;

[[nodiscard]] std::size_t nextApproximationGuardDigits(std::size_t current) {
    const std::size_t growth = std::max<std::size_t>(8, current / 2);
    if (growth > std::numeric_limits<std::size_t>::max() - current)
        throw std::overflow_error("Approximation precision is too large");
    return current + growth;
}

[[nodiscard]] numeric::DecimalApproximation reduceApproximationPrecision(
    const numeric::DecimalApproximation& value,
    std::size_t precisionDigits) {
    const std::size_t available = value.requestedSignificantDigits();
    if (available != 0 && precisionDigits >= available)
        return value;

    // VerifiedApproximationは数値算法の候補点でありrigorous enclosureではない。
    // 精度を下げてもcertified constructorへ通して証明済みに昇格させず，
    // 元の数値点を低い表示精度へ再量子化したVerified値として保持する。
    if (!value.hasRigorousEnclosure())
        return numeric::DecimalApproximation::fromVerifiedValueSignificant(
            numeric::RealNumber{value.certifiedLower()}, precisionDigits);

    // 桁数を下げる場合も元のInformationEnclosureを保持し，
    // 新しい表示丸め量子だけを追加で情報量上限へ反映する。
    if (const auto rounded = numeric::DecimalApproximation::fromCertifiedIntervalWithInformationSignificant(
        value.certifiedLower(),
        value.certifiedUpper(),
        value.informationLower(),
        value.informationUpper(),
        precisionDigits))
        return *rounded;

    // 元の保証区間が粗く、より低い桁への丸め境界を跨ぐ特殊caseでは、
    // 情報を捨てて誤った桁へ丸めず既存の近似値を保持する。
    return value;
}

[[nodiscard]] expression::Expr reduceApproximationPrecision(
    const numeric::ComplexDecimalApproximation& value,
    std::size_t precisionDigits) {
    const auto real = reduceApproximationPrecision(value.real(), precisionDigits);
    const auto imaginary = reduceApproximationPrecision(value.imaginary(), precisionDigits);
    return expression::Expr{numeric::ComplexDecimalApproximation::fromComponents(
        real, imaginary, value.realExactlyZero(), value.imaginaryExactlyZero())};
}

[[nodiscard]] bool isBooleanExpression(const expression::Expr& expression) {
    if (expression.isBoolean())
        return true;
    if (!expression.isCall())
        return false;

    const std::string_view head = expression.asCall().head.view();
    return head == builtins::names::less
        || head == builtins::names::lessEqual
        || head == builtins::names::greater
        || head == builtins::names::greaterEqual
        || head == builtins::names::equal
        || head == builtins::names::notEqual
        || head == builtins::names::logicalAnd;
}

void checkExpressionBigIntegerBits(const expression::Expr& expression) {
    if (!currentEvaluationBudget())
        return;

    const auto realBits = [](const numeric::RealNumber& value) {
        if (value.isInteger())
            return value.asInteger().bitLength();
        const numeric::Rational& rational = value.asRational();
        return std::max(
            rational.numerator().bitLength(),
            rational.denominator().bitLength());
    };
    const auto checkNumber = [&](const numeric::Number& value) {
        const std::size_t bits = value.isReal()
            ? realBits(value.asReal())
            : std::max(
                realBits(value.asComplex().real),
                realBits(value.asComplex().imaginary));
        checkEvaluationBigIntegerBits(bits);
    };

    std::vector<expression::Expr> pending{expression};
    while (!pending.empty()) {
        expression::Expr current = std::move(pending.back());
        pending.pop_back();
        if (current.isNumber()) {
            checkNumber(current.asNumber());
            continue;
        }
        if (current.isCall()) {
            for (const expression::Expr& argument : current.asCall().arguments)
                pending.push_back(argument);
            continue;
        }
        if (current.isArray()) {
            const expression::ArrayExpr& array = current.asArray();
            for (std::size_t i = 0; i < array.size(); ++i) {
                switch (array.storedKindAt(i)) {
                case expression::ArrayStorageKind::Integer:
                case expression::ArrayStorageKind::Rational:
                case expression::ArrayStorageKind::Number:
                    checkNumber(array.exactNumber(i));
                    break;
                case expression::ArrayStorageKind::Generic:
                    pending.push_back(array.element(i));
                    break;
                case expression::ArrayStorageKind::DecimalApproximation:
                case expression::ArrayStorageKind::ComplexDecimalApproximation:
                    break;
                }
            }
            continue;
        }
        if (current.isList()) {
            for (const expression::Expr& element : current.asList().elements)
                pending.push_back(element);
            continue;
        }
        if (current.isSolutionSet()) {
            const solver::SolutionSet& solutions = current.asSolutionSet();
            for (const solver::SolutionBranch& branch : solutions.branches())
                for (const solver::SolutionBinding& binding : branch.bindings)
                    pending.push_back(binding.value);
            for (const solver::SolutionCase& solutionCase : solutions.cases())
                for (const solver::SolutionBranch& branch : solutionCase.branches)
                    for (const solver::SolutionBinding& binding : branch.bindings)
                        pending.push_back(binding.value);
        }
    }
}

void consumeGeneratedExpression(const expression::Expr& expression) {
    if (!currentEvaluationBudget())
        return;

    checkExpressionBigIntegerBits(expression);
    consumeEvaluationBudget(
        EvaluationResource::GeneratedNode,
        simplification::measureExpressionCost(expression).nodes);
}

} // namespace

Evaluator::Evaluator(
    Environment& environment,
    const BuiltinRegistry& registry,
    UserFunctionRegistry* userFunctions,
    const symbols::SymbolRegistry& symbolRegistry,
    const mathematics::MathRegistry& mathematics,
    const mathematics::AngleSemantics& angleSemantics)
    : environment_(environment),
      registry_(registry),
      userFunctions_(userFunctions),
      symbolRegistry_(symbolRegistry),
      mathematics_(mathematics),
      angleSemantics_(angleSemantics) {}

expression::Expr Evaluator::evaluate(const expression::Expr& expression) {
    EvaluationBudget budget{limits_};
    EvaluationContext context{};
    context.budget = currentEvaluationBudget() ? currentEvaluationBudget() : &budget;
    if (context_)
        context = *context_;
    return evaluateMachine(expression, origins_, &context);
}

expression::Expr Evaluator::evaluate(
    const expression::Expr& expression,
    const expression::OriginMap& origins) {
    EvaluationBudget budget{limits_};
    EvaluationContext context{};
    context.budget = currentEvaluationBudget() ? currentEvaluationBudget() : &budget;
    return evaluateMachine(expression, &origins, &context);
}

expression::Expr Evaluator::evaluate(
    const expression::Expr& expression,
    const expression::OriginMap& origins,
    EvaluationContext context) {
    if (!context.budget) {
        EvaluationBudget budget{limits_};
        context.budget = &budget;
        return evaluateMachine(expression, &origins, &context);
    }
    return evaluateMachine(expression, &origins, &context);
}

void Evaluator::setDepthLimit(std::size_t limit) {
    if (limit == 0)
        throw std::invalid_argument("Evaluation depth limit must be greater than zero");

    limits_.maxDepth = limit;
}

std::size_t Evaluator::depthLimit() const noexcept {
    return limits_.maxDepth;
}

void Evaluator::setEvaluationLimits(EvaluationLimits limits) {
    if (limits.maxDepth == 0)
        throw std::invalid_argument("Evaluation depth limit must be greater than zero");
    limits_ = std::move(limits);
}

const EvaluationLimits& Evaluator::evaluationLimits() const noexcept {
    return limits_;
}

void Evaluator::reseedRandomFromEntropy() {
    static_cast<void>(randomEngine_.reseedFromEntropy());
}

bool Evaluator::isMaterializationProtected(
    const expression::Symbol& symbol) const noexcept {
    for (auto protection = materializationProtectedSymbols_.rbegin();
         protection != materializationProtectedSymbols_.rend(); ++protection) {
        if (!protection->symbol.sameIdentity(symbol))
            continue;
        const auto bindingDepth = environment_.localBindingDepth(symbol);
        // 内側の反復変数・仮引数は外側binderをshadowする。新しいbinder自身は
        // そのscope深さで再保護するため，D[x^2,x]等の制御変数は置換されない。
        return !bindingDepth || *bindingDepth <= protection->localDepth;
    }
    return false;
}

std::optional<Evaluator::PreparedBinder> Evaluator::prepareUserFunctionBinder(
    const expression::Expr& source, BuiltinId id) const {
    if (activeUserFunctions_.empty())
        return std::nullopt;
    const auto& call = source.asCall();
    const auto scope = detail::binderScope(call, id, registry_);
    if (scope.declarations.empty())
        return std::nullopt;
    PreparedBinder prepared{source, {}};
    for (const auto& position : scope.declarations) {
        const auto& variable = position.variable;
        const auto alreadyRenamed = std::any_of(
            prepared.names.begin(), prepared.names.end(),
            [&](const auto& pair) { return pair.first.sameIdentity(variable); });
        if (alreadyRenamed || symbolRegistry_.isProtected(variable))
            continue;
        bool captures = false;
        for (const auto& frame : activeUserFunctions_) {
            for (const auto& parameter : frame.definition->parameters) {
                const auto* value = environment_.find(parameter);
                if (!value || isMaterializationProtected(parameter)
                    || std::any_of(scope.declarations.begin(), scope.declarations.end(),
                        [&](const auto& slot) { return slot.variable.sameIdentity(parameter); }))
                    continue;
                if (std::any_of(scope.bodies.begin(), scope.bodies.end(),
                        [&](std::size_t i) { return detail::mentionsSymbol(call.arguments[i], parameter); })
                    && detail::mentionsSymbol(*value, variable)) {
                    captures = true;
                    break;
                }
            }
            if (captures)
                break;
        }
        if (!captures)
            continue;
        expression::Symbol fresh;
        for (std::size_t i = 1; ; ++i) {
            fresh = symbolRegistry_.internLocalVariable(variable.name() + "Local" + std::to_string(i));
            if (environment_.contains(fresh)
                || detail::mentionsSymbol(prepared.expression, fresh, &environment_, userFunctions_))
                continue;
            const bool used = std::any_of(activeUserFunctions_.begin(), activeUserFunctions_.end(),
                [&](const auto& frame) {
                    return std::any_of(frame.call.arguments.begin(), frame.call.arguments.end(),
                        [&](const auto& value) { return detail::mentionsSymbol(value, fresh); });
                });
            if (!used)
                break;
        }
        auto args = prepared.expression.asCall().arguments;
        detail::renameBinder(args, scope, variable, fresh);
        prepared.expression = expression::Expr::rebuildCall(call, std::move(args));
        prepared.names.emplace_back(variable, fresh);
    }
    if (prepared.names.empty())
        return std::nullopt;
    return prepared;
}

void Evaluator::restoreUserFunctionBinderNames(
    expression::Expr& value, std::span<const BinderName> names) const {
    for (const auto& [original, fresh] : names) {
        if (!detail::mentionsSymbol(value, fresh))
            continue;
        value = detail::restoreBinderVariable(value, fresh, original, registry_);
        simplification::SimplificationContext context{registry_, mathematics_, angleSemantics_};
        context.predefinedSymbols = &symbolRegistry_;
        value = simplification::Simplifier{}.simplify(value, context);
    }
}

expression::Expr Evaluator::evaluateMachine(
    const expression::Expr& expression,
    const expression::OriginMap* origins,
    const EvaluationContext* context,
    const mathematics::AngleSemantics* plotAngles) {
    const std::size_t initialLocalDepth = environment_.localDepth();
    EvaluationBudgetScope budgetScope{context ? context->budget : nullptr};
    const EvaluationContext* previousContext = context_;
    const expression::OriginMap* previousOrigins = origins_;
    const std::size_t previousResolvingSize = resolvingSymbols_.size();
    const std::size_t previousFunctionSize = activeUserFunctions_.size();
    const std::size_t previousReplayDepth = replayedInputs_.size();
    const std::size_t previousApproximationSize = approximationContexts_.size();
    const std::size_t previousDepth = activeEvaluationDepth_;
    context_ = context;
    origins_ = origins;

    std::vector<EvaluationTask> tasks;
    std::vector<expression::Expr> results;
    tasks.reserve(64);
    results.reserve(64);
    tasks.emplace_back(EvaluateTask{expression, origins, previousDepth + 1});

    const auto previousAngles = angleSemantics_;
    if (plotAngles)
        angleSemantics_ = std::cref(*plotAngles);
    auto cleanup = [&] {
        angleSemantics_ = previousAngles;
        while (environment_.localDepth() > initialLocalDepth)
            environment_.popScope();
        resolvingSymbols_.resize(previousResolvingSize);
        activeUserFunctions_.resize(previousFunctionSize);
        replayedInputs_.resize(previousReplayDepth);
        approximationContexts_.resize(previousApproximationSize);
        activeEvaluationDepth_ = previousDepth;
        origins_ = previousOrigins;
        context_ = previousContext;
    };

    try {
        while (!tasks.empty()) {
            consumeEvaluationBudget(EvaluationResource::EvaluationStep);
            EvaluationTask task = std::move(tasks.back());
            tasks.pop_back();
            const TaskSource source = taskSource(task);
            origins_ = source.origins;

            try {
                std::visit(Overloaded{
                    [&](const EvaluateTask& current) {
                        activeEvaluationDepth_ = current.depth;
                        if (EvaluationBudget* budget = currentEvaluationBudget())
                            budget->checkDepth(current.depth);

                        switch (current.expression.kind()) {
                        case expression::ExprKind::Number:
                            checkExpressionBigIntegerBits(current.expression);
                            results.push_back(current.expression);
                            return;

                        case expression::ExprKind::DecimalApproximation:
                        case expression::ExprKind::ComplexDecimalApproximation:
                        case expression::ExprKind::Boolean:
                        case expression::ExprKind::String:
                            results.push_back(current.expression);
                            return;

                        case expression::ExprKind::SolutionSet:
                            checkExpressionBigIntegerBits(current.expression);
                            results.push_back(current.expression);
                            return;

                        case expression::ExprKind::Symbol: {
                            const expression::Symbol symbol = current.expression.asSymbol();
                            if (isMaterializationProtected(symbol)) {
                                results.push_back(current.expression);
                                return;
                            }
                            const expression::Expr* binding = environment_.find(symbol);
                            if (!binding) {
                                // 未束縛SymbolはCASの自由記号として保持する。
                                // simplify / D / integrate / solve等のsymbolic evaluationはこの意味論を共有する。
                                results.push_back(current.expression);
                                return;
                            }

                            // iterator値と函数実引数は呼出元で既に評価したsnapshotである。
                            // 現在の仮引数scopeで再評価すると f[x,y] の実引数 y が捕捉される。
                            if (environment_.containsLocal(symbol)) {
                                results.push_back(*binding);
                                return;
                            }

                            if (std::find(resolvingSymbols_.begin(), resolvingSymbols_.end(), symbol)
                                != resolvingSymbols_.end())
                                error::throwCalcError(
                                    error::CalcErrorType::Evaluation,
                                    "Cyclic symbol definition: " + symbol.name());

                            resolvingSymbols_.push_back(symbol);
                            tasks.emplace_back(FinishSymbolTask{symbol});
                            tasks.emplace_back(EvaluateTask{*binding, current.origins, current.depth + 1});
                            return;
                        }

                        case expression::ExprKind::Array: {
                            const expression::ArrayExpr& array = current.expression.asArray();
                            consumeEvaluationBudget(
                                EvaluationResource::DenseArrayElement, array.size());
                            checkExpressionBigIntegerBits(current.expression);
                            const auto entries = array.expressionEntries();
                            if (entries.empty()) {
                                results.push_back(current.expression);
                                return;
                            }

                            std::vector<std::size_t> indices;
                            indices.reserve(entries.size());
                            for (const auto& entry : entries)
                                indices.push_back(entry.index);
                            tasks.emplace_back(BuildArrayTask{
                                current.expression, std::move(indices), current.origins});
                            for (auto iterator = entries.rbegin(); iterator != entries.rend(); ++iterator)
                                tasks.emplace_back(EvaluateTask{
                                    iterator->expression, current.origins, current.depth + 1});
                            return;
                        }

                        case expression::ExprKind::List: {
                            const expression::ListExpr& list = current.expression.asList();
                            tasks.emplace_back(BuildListTask{
                                current.expression,
                                list.elements.size(),
                                current.origins
                            });
                            for (auto iterator = list.elements.rbegin(); iterator != list.elements.rend(); ++iterator)
                                tasks.emplace_back(EvaluateTask{*iterator, current.origins, current.depth + 1});
                            return;
                        }

                        case expression::ExprKind::Call: {
                            const expression::CallExpr& call = current.expression.asCall();
                            if (const BuiltinDefinition* definition = registry_.find(call.head)) {
                                if (!definition->acceptsArity(call.arguments.size()))
                                    error::throwCalcError(
                                        error::CalcErrorType::Type,
                                        arityMessage(*definition));

                                const auto plotAngle = requestedPlotAngle(call, definition->id, registry_);
                                if (plotAngle && *plotAngle != angleSemantics_.get().defaultUnit()) {
                                    // Evaluate constants, iterator bounds and options in the same
                                    // angle unit that will later be used for sampling the curve.
                                    const mathematics::AngleSemantics captured{*plotAngle};
                                    results.push_back(evaluateMachine(current.expression, current.origins, context_, &captured));
                                    return;
                                }

                                if (auto prepared = prepareUserFunctionBinder(current.expression, definition->id)) {
                                    tasks.emplace_back(RestoreBinderNamesTask{
                                        std::move(prepared->names), findOrigin({&current.expression, current.origins})});
                                    tasks.emplace_back(EvaluateTask{
                                        std::move(prepared->expression), current.origins, current.depth});
                                    return;
                                }

                                // リテラルRootからなる実代数式は，同一体の座標で最後まで計算する。
                                // 入力が対象外なら従来の逐次評価へ戻る。
                                if (current.depth == 1
                                    && (definition->id == BuiltinId::Add
                                        || definition->id == BuiltinId::Subtract
                                        || definition->id == BuiltinId::Multiply)
                                    && (!currentEvaluationBudget()
                                        || currentEvaluationBudget()->limits().maxDepth >= 16)) {
                                    checkExpressionBigIntegerBits(current.expression);
                                    if (auto combined = symbolic::evaluateRealAlgebraicFieldTree(
                                            current.expression, registry_)) {
                                        consumeGeneratedExpression(*combined);
                                        results.push_back(std::move(*combined));
                                        return;
                                    }
                                }

                                // Ifだけは条件結果を見てから片側の枝だけを積む。
                                if (definition->id == BuiltinId::If) {
                                    tasks.emplace_back(IfConditionTask{
                                        current.expression,
                                        current.origins,
                                        current.depth + 1
                                    });
                                    tasks.emplace_back(EvaluateTask{
                                        call.arguments[0],
                                        current.origins,
                                        current.depth + 1
                                    });
                                    return;
                                }

                                if (definition->id == BuiltinId::Cases) {
                                    const auto scheduleBranch = [&](std::size_t index) {
                                        if (index >= call.arguments.size()) {
                                            const auto* indeterminate = symbolRegistry_.find(
                                                symbols::PredefinedSymbolId::Indeterminate);
                                            if (!indeterminate)
                                                error::throwCalcError(
                                                    error::CalcErrorType::Internal,
                                                    "Indeterminate symbol is not registered");
                                            results.emplace_back(indeterminate->symbol);
                                            return;
                                        }
                                        const expression::Expr& branchExpression = call.arguments[index];
                                        if (!branchExpression.isCall()
                                            || !branchExpression.asCall().head.sameIdentity(
                                                registry_.symbol(BuiltinId::CaseBranch))
                                            || branchExpression.asCall().arguments.empty()
                                            || branchExpression.asCall().arguments.size() > 2)
                                            error::throwCalcError(
                                                error::CalcErrorType::Type,
                                                "cases contains an invalid branch");
                                        const auto& branch = branchExpression.asCall().arguments;
                                        if (branch.size() == 1) {
                                            tasks.emplace_back(EvaluateTask{
                                                branch[0], current.origins, current.depth + 1});
                                            return;
                                        }
                                        tasks.emplace_back(CasesConditionTask{
                                            current.expression, index, current.origins, current.depth + 1});
                                        tasks.emplace_back(EvaluateTask{
                                            branch[1], current.origins, current.depth + 1});
                                    };
                                    scheduleBranch(0);
                                    return;
                                }

                                // Nだけは値を先にexact評価すると、FFT等が巨大なexact中間式を構築した後でしか
                                // 近似要求を知れない。第1引数を保持し、precisionを先に評価してから子式へ伝播する。
                                if (definition->id == BuiltinId::NumericalApproximation) {
                                    tasks.emplace_back(BeginNumericalApproximationTask{
                                        current.expression,
                                        current.origins,
                                        current.depth + 1
                                    });
                                    if (call.arguments.size() == 2)
                                        tasks.emplace_back(EvaluateTask{
                                            call.arguments[1],
                                            current.origins,
                                            current.depth + 1
                                        });
                                    return;
                                }

                                const bool finiteAggregateIterator =
                                    isFiniteAggregateIteratorCall(definition->id, call);

                                tasks.emplace_back(DispatchBuiltinTask{
                                    current.expression,
                                    definition,
                                    current.origins,
                                    current.depth
                                });

                                if (definition->id == BuiltinId::ArrayGet
                                    && call.arguments.size() <= 3 && call.arguments.back().isSymbol()) {
                                    tasks.emplace_back(EvaluateAtSelectorsTask{
                                        current.expression, current.origins, current.depth + 1});
                                    tasks.emplace_back(EvaluateTask{
                                        call.arguments.front(), current.origins, current.depth + 1});
                                    return;
                                }
                                for (std::size_t index = call.arguments.size(); index-- > 0;) {
                                    // 追加引数は適用先のHold規則で評価する。特にD/solveの
                                    // 制御変数をmap自身がsession値へ変換してはならない。
                                    if (definition->id == BuiltinId::Map && index >= 2) {
                                        tasks.emplace_back(PushResultTask{call.arguments[index]});
                                        continue;
                                    }
                                    if (finiteAggregateIterator) {
                                        if (index == 0) {
                                            tasks.emplace_back(PushResultTask{call.arguments[index]});
                                            continue;
                                        }
                                        if (index == 1) {
                                            scheduleTableIteratorSpecArgument(
                                                tasks,
                                                call.arguments[index],
                                                current.origins,
                                                current.depth + 1);
                                            continue;
                                        }
                                    }
                                    if (definition->argumentEvaluation == ArgumentEvaluation::HoldFirstAndIteratorSpec
                                        && index == 1) {
                                        scheduleIteratorSpecArgument(
                                            tasks,
                                            call.arguments[index],
                                            current.origins,
                                            current.depth + 1);
                                        continue;
                                    }
                                    if (definition->argumentEvaluation == ArgumentEvaluation::HoldFirstAndTableIteratorSpec
                                        && index == 1) {
                                        scheduleTableIteratorSpecArgument(
                                            tasks,
                                            call.arguments[index],
                                            current.origins,
                                            current.depth + 1);
                                        continue;
                                    }

                                    const bool held = definition->argumentEvaluation == ArgumentEvaluation::HoldAll
                                        || (definition->argumentEvaluation == ArgumentEvaluation::HoldFirst && index == 0)
                                        || (definition->argumentEvaluation == ArgumentEvaluation::HoldFirstTwo && index < 2)
                                        || (definition->argumentEvaluation == ArgumentEvaluation::HoldSecond && index == 1)
                                        || (definition->argumentEvaluation == ArgumentEvaluation::HoldFirstAndIteratorSpec && index == 0)
                                        || (definition->argumentEvaluation == ArgumentEvaluation::HoldFirstAndTableIteratorSpec && index == 0);
                                    if (held)
                                        tasks.emplace_back(PushResultTask{call.arguments[index]});
                                    else
                                        tasks.emplace_back(EvaluateTask{
                                            call.arguments[index],
                                            current.origins,
                                            current.depth + 1
                                        });
                                }
                                return;
                            }

                            if (userFunctions_) {
                                if (const UserFunctionDefinition* definition = userFunctions_->find(
                                    call.head,
                                    call.arguments.size())) {
                                    tasks.emplace_back(EnterUserFunctionTask{
                                        current.expression,
                                        definition,
                                        current.origins,
                                        current.depth + 1
                                    });
                                    for (auto iterator = call.arguments.rbegin(); iterator != call.arguments.rend(); ++iterator)
                                        tasks.emplace_back(EvaluateTask{
                                            *iterator,
                                            current.origins,
                                            current.depth + 1
                                        });
                                    return;
                                }

                                if (userFunctions_->contains(call.head))
                                    error::throwCalcError(
                                        error::CalcErrorType::Type,
                                        userFunctionArityMessage(*userFunctions_, call.head, call.arguments.size()));
                            }

                            std::string message = "Unknown function: " + call.head.name();
                            if (const auto suggestion = registry_.suggestSpelling(call.head.view());
                                !suggestion.empty())
                                message += ". Did you mean '" + suggestion + "'?";
                            error::throwCalcError(error::CalcErrorType::Name, std::move(message));
                        }
                        }

                        error::throwCalcError(
                            error::CalcErrorType::Internal,
                            "Unknown expression kind");
                    },
                    [&](const EvaluateAtSelectorsTask& current) {
                        const auto& args = current.expression.asCall().arguments;
                        bool holdLast = false;
                        if (results.back().isSolutionSet()) {
                            const auto& variables = results.back().asSolutionSet().variables();
                            holdLast = args.size() == 3 || std::any_of(variables.begin(), variables.end(),
                                [&](const auto& v) { return v.symbol.sameIdentity(args.back().asSymbol()); });
                        }
                        for (std::size_t i = args.size(); i-- > 1;) {
                            if (holdLast && i + 1 == args.size()) tasks.emplace_back(PushResultTask{args[i]});
                            else tasks.emplace_back(EvaluateTask{args[i], current.origins, current.depth});
                        }
                    },
                    [&](const PushResultTask& current) {
                        results.push_back(current.expression);
                    },
                    [&](const FinishSymbolTask& current) {
                        if (resolvingSymbols_.empty() || resolvingSymbols_.back() != current.symbol)
                            error::throwCalcError(
                                error::CalcErrorType::Internal,
                                "Symbol resolution stack is inconsistent");
                        resolvingSymbols_.pop_back();
                    },
                    [&](const BuildArrayTask& current) {
                        std::vector<expression::Expr> elements = takeResults(
                            results, current.expressionIndices.size());
                        expression::Expr rebuilt = expression::rebuildEvaluatedArray(
                            current.sourceExpression.asArray(),
                            current.expressionIndices,
                            std::move(elements));
                        consumeGeneratedExpression(rebuilt);
                        results.push_back(std::move(rebuilt));
                    },
                    [&](const BuildListTask& current) {
                        std::vector<expression::Expr> elements = takeResults(results, current.elementCount);
                        expression::Expr rebuilt = expression::braceValue(std::move(elements));
                        consumeGeneratedExpression(rebuilt);
                        results.push_back(std::move(rebuilt));
                    },
                    [&](const DispatchBuiltinTask& current) {
                        const expression::CallExpr& call = current.expression.asCall();
                        std::vector<expression::Expr> arguments = takeResults(results, call.arguments.size());

                        if (current.definition->id == BuiltinId::InputHistory) {
                            const auto number = inputHistoryNumber(arguments.front());
                            const auto& input = *context_->inputs[number - 1];
                            consumeGeneratedExpression(input);
                            replayedInputs_.push_back(number);
                            tasks.emplace_back(FinishInputReplayTask{});
                            tasks.emplace_back(EvaluateTask{input, nullptr, current.depth + 1});
                            return;
                        }
                        if (current.definition->id == BuiltinId::Map) {
                            if (!arguments[0].isSymbol())
                                error::throwCalcError(
                                    error::CalcErrorType::Type,
                                    "map first argument must be a function symbol");
                            if (!arguments[1].isArray() && !arguments[1].isList())
                                error::throwCalcError(error::CalcErrorType::Type,
                                    "map expects an Array or brace value as its second argument");
                            std::optional<std::size_t> level;
                            std::vector<expression::Expr> extraArguments;
                            if (arguments.size() >= 3) {
                                expression::Expr spec = arguments[2];
                                if (!spec.isArray() && !spec.isList())
                                    spec = evaluate(spec);
                                if (arguments.size() == 3 && (spec.isArray() || spec.isList())) {
                                    extraArguments = expression::braceChildren(spec);
                                }
                                else {
                                    if (!spec.isNumber() || !spec.asNumber().isReal()
                                        || !spec.asNumber().asReal().isInteger())
                                        error::throwCalcError(error::CalcErrorType::Type,
                                            "map level must be an exact integer; use -1 for scalar leaves");
                                    const auto& integer = spec.asNumber().asReal().asInteger();
                                    if (integer != numeric::BigInt{-1}) {
                                        const auto parsed = numeric::tryToUint64(integer);
                                        if (!parsed || *parsed > std::numeric_limits<std::size_t>::max())
                                            error::throwCalcError(error::CalcErrorType::Domain,
                                                "map level must be -1 or a nonnegative machine-size integer");
                                        level = static_cast<std::size_t>(*parsed);
                                    }
                                    if (arguments.size() == 4) {
                                        expression::Expr extras = arguments[3];
                                        if (!extras.isArray() && !extras.isList())
                                            extras = evaluate(extras);
                                        if (!extras.isArray() && !extras.isList())
                                            error::throwCalcError(error::CalcErrorType::Type,
                                                "map extra arguments must be a brace value");
                                        extraArguments = expression::braceChildren(extras);
                                    }
                                }
                            }
                            std::vector<std::size_t> path;
                            scheduleMapCalls(tasks, arguments[1], arguments[0].asSymbol(), extraArguments,
                                level, path, current.depth, current.origins, findOrigin(source));
                            return;
                        }

                        if ((current.definition->id == BuiltinId::Sum
                                || current.definition->id == BuiltinId::Product)
                            && isFiniteAggregateIteratorCall(
                                current.definition->id, call)) {
                            // 多重iteratorはtableと同じく左側を外側としてnested callへ落とす。
                            if (const auto sequence = tableIteratorSequence(arguments[1])) {
                                expression::Expr nested = arguments[0];
                                for (auto iterator = sequence->rbegin(); iterator != sequence->rend(); ++iterator)
                                    nested = expression::Expr::call(
                                        call.head, {std::move(nested), *iterator});
                                tasks.emplace_back(EvaluateTask{
                                    std::move(nested), current.origins, current.depth + 1});
                                return;
                            }

                            const auto spec = parseTableIteratorSpec(arguments[1]);
                            if (!spec)
                                error::throwCalcError(
                                    error::CalcErrorType::Type,
                                    "sum/prod iterator must be {symbol,end}, {symbol,lower,upper}, {symbol,lower,upper,step}, {symbol,{values...}}, or a brace value of such iterators");

                            if (spec->values) {
                                // 値列のsum/prodもtableと同じ局所binderを使い，空列のidentityと
                                // scalar aggregateの既存規則へ戻す。値列をsymbolic boundへ渡さない。
                                auto table = expression::Expr::call(registry_.symbol(BuiltinId::Table),
                                    {arguments[0], arguments[1]});
                                tasks.emplace_back(EvaluateTask{
                                    current.definition->id == BuiltinId::Sum
                                        ? finiteSumOfTable(evaluate(table), registry_)
                                        : expression::Expr::call(call.head, {std::move(table)}),
                                    current.origins, current.depth + 1});
                                return;
                            }

                            if (current.definition->id == BuiltinId::Sum
                                && preferExplicitFiniteSums_ && smallExactIterator(*spec)) {
                                auto table = expression::Expr::call(
                                    registry_.symbol(BuiltinId::Table), {arguments[0], arguments[1]});
                                tasks.emplace_back(EvaluateTask{
                                    finiteSumOfTable(evaluate(table), registry_),
                                    current.origins, current.depth + 1});
                                return;
                            }

                            // binder変数だけを現在のsession定義から保護し，その他の係数・user symbolは
                            // 通常どおりmaterializeしてからsymbolic kernelへ渡す。
                            const std::size_t previousProtectedSize = materializationProtectedSymbols_.size();
                            materializationProtectedSymbols_.push_back(
                                HeldSymbolProtection{spec->variable, environment_.localDepth()});
                            std::optional<expression::Expr> materializedBody;
                            try {
                                materializedBody = evaluate(
                                    resolveHeldHistoryReferences(arguments[0]));
                                materializationProtectedSymbols_.resize(previousProtectedSize);
                            }
                            catch (...) {
                                materializationProtectedSymbols_.resize(previousProtectedSize);
                                throw;
                            }
                            expression::Expr body = std::move(*materializedBody);

                            const auto closed = current.definition->id == BuiltinId::Sum
                                ? symbolic::finiteSymbolicSum(
                                    body, *spec, registry_, mathematics_, angleSemantics_)
                                : symbolic::finiteSymbolicProduct(
                                    body, *spec, registry_, mathematics_, angleSemantics_);
                            if (closed) {
                                tasks.emplace_back(EvaluateTask{
                                    *closed, current.origins, current.depth + 1});
                                return;
                            }

                            // 閉形式が無い場合もexact finite rangeなら明示展開して既存builtin評価へ戻す。
                            // 大きな列はEvaluationBudgetがexactRangeValues側で制御する。
                            if (exactIteratorBounds(*spec)) {
                                std::vector<expression::Expr> values = builtins::exactRangeValues(
                                    spec->rangeArguments,
                                    current.definition->id == BuiltinId::Sum ? "sum" : "prod");
                                constexpr std::size_t maximumExplicitTerms = 4096;
                                if (values.size() <= maximumExplicitTerms) {
                                    if (current.definition->id == BuiltinId::Sum) {
                                        auto table = expression::Expr::call(registry_.symbol(BuiltinId::Table),
                                            {arguments[0], expression::braceValue({
                                                expression::Expr{spec->variable},
                                                expression::braceValue(std::move(values))})});
                                        tasks.emplace_back(EvaluateTask{
                                            finiteSumOfTable(evaluate(table), registry_),
                                            current.origins, current.depth + 1});
                                        return;
                                    }
                                    std::vector<expression::Expr> terms;
                                    terms.reserve(values.size());
                                    for (const expression::Expr& value : values)
                                        terms.push_back(symbolic::substituteSymbol(
                                            body, spec->variable, value));
                                    expression::Expr expanded = expression::Expr::call(
                                        call.head, std::move(terms));
                                    tasks.emplace_back(EvaluateTask{
                                        std::move(expanded), current.origins, current.depth + 1});
                                    return;
                                }
                            }

                            // unsupported symbolic familyは値を捏造せず，materialize済みbodyで保持する。
                            expression::Expr held = expression::Expr::call(
                                call.head, {std::move(body), arguments[1]});
                            consumeGeneratedExpression(held);
                            results.push_back(std::move(held));
                            return;
                        }

                        if (current.definition->id == BuiltinId::Table) {
                            // {{i,...},{j,...},...} は左から外側iteratorとして解釈する。
                            // 既存の単一iterator評価器へ nested table callとして落とすことで，
                            // scope・range・budget semanticsを二重実装しない。
                            if (const auto sequence = tableIteratorSequence(arguments[1])) {
                                expression::Expr nested = arguments[0];
                                const auto origin = findOrigin(source);
                                auto sequenceOrigins = origin
                                    ? std::make_shared<expression::OriginMap>(*current.origins) : nullptr;
                                for (auto iterator = sequence->rbegin(); iterator != sequence->rend(); ++iterator) {
                                    nested = expression::Expr::call(call.head, {std::move(nested), *iterator});
                                    if (sequenceOrigins) sequenceOrigins->record(nested, origin->span);
                                }
                                tasks.emplace_back(FinishTableSequenceTask{sequenceOrigins});
                                tasks.emplace_back(EvaluateTask{std::move(nested),
                                    sequenceOrigins ? sequenceOrigins.get() : current.origins, current.depth + 1});
                                return;
                            }

                            const auto spec = parseTableIteratorSpec(arguments[1]);
                            if (!spec)
                                error::throwCalcError(
                                    error::CalcErrorType::Type,
                                    "table iterator must be {symbol, end}, {symbol, lower, upper}, {symbol, lower, upper, step}, {symbol, {values...}}, or a brace value of such iterators");
                            std::vector<expression::Expr> values = spec->values
                                ? expression::braceChildren(*spec->values)
                                : builtins::exactRangeValues(spec->rangeArguments, "table");
                            tasks.emplace_back(BuildTableTask{values.size()});
                            for (std::size_t i = values.size(); i-- > 0;) {
                                tasks.emplace_back(BeginLocalScopeTask{spec->variable, std::move(values[i]),
                                    {arguments[0], current.origins, current.depth + 1}, findOrigin(source), i});
                            }
                            return;
                        }

                        expression::Expr dispatched = [&]() {
                            const bool hasDedicatedApproxArithmetic =
                                current.definition->id == BuiltinId::Add
                                || current.definition->id == BuiltinId::Subtract
                                || current.definition->id == BuiltinId::Multiply
                                || current.definition->id == BuiltinId::Divide
                                || current.definition->id == BuiltinId::Negate;
                            if (!hasDedicatedApproxArithmetic) {
                                expression::Expr approximateCall = expression::Expr::call(
                                    call.head,
                                    std::vector<expression::Expr>{arguments.begin(), arguments.end()});
                                if (const auto approximate = approximation::evaluateApproximateExpression(
                                        approximateCall, registry_, mathematics_, angleSemantics_))
                                    return *approximate;
                            }

                            expression::Expr result = dispatchBuiltin(*current.definition, call, arguments);
                            // log2/log10/fract等は通常Evaluatorでprimitiveへrewriteされる。
                            // rewrite後の式にも近似値が残る場合、同じcertified経路へ一度だけ再投入し、
                            // wrapper builtinごとのDecimalApproximation分岐を増やさない。
                            if (!hasDedicatedApproxArithmetic && result.isCall()) {
                                if (const auto approximate = approximation::evaluateApproximateExpression(
                                        result, registry_, mathematics_, angleSemantics_))
                                    return *approximate;
                            }
                            return result;
                        }();

                        // 組み込み函数が局所的に評価した後、共通Simplifierへ一度通す。
                        // これにより Exp[Log[Pi]] のような複数函数にまたがる安全な書換えを各builtinへ重複実装せず、同じ数学知識へ集約する。
                        const bool pureForPostSimplification =
                            current.definition->id != BuiltinId::Set
                            && current.definition->id != BuiltinId::SetDelayed
                            && current.definition->id != BuiltinId::Rule
                            && current.definition->id != BuiltinId::If
                            && current.definition->id != BuiltinId::Cases
                            && current.definition->id != BuiltinId::CaseBranch
                            && current.definition->id != BuiltinId::History
                            && current.definition->id != BuiltinId::OutputHistory
                            && current.definition->id != BuiltinId::Explain
                            && current.definition->id != BuiltinId::Exit
                            && current.definition->id != BuiltinId::Clear
                            && current.definition->id != BuiltinId::Definitions
                            && current.definition->id != BuiltinId::Undefine
                            // 明示的な正規形変換は各engineが返した形そのものに意味がある。
                            // automatic Simplifierで直後に並べ替えない。
                            && current.definition->id != BuiltinId::Expand
                            && current.definition->id != BuiltinId::Factor
                            && current.definition->id != BuiltinId::Collect
                            && current.definition->id != BuiltinId::Solve;
                        if (pureForPostSimplification) {
                            // N内では要求精度付きの最終化が式全体を扱う。
                            // 通常評価ではscalar／Array／Listの完成した成分式を
                            // 一度だけ丸め，中間演算で入力情報を削らない。
                            if (!currentApproximationContext())
                                dispatched = approximation::materializeApproximateArithmetic(
                                    dispatched, registry_, mathematics_, angleSemantics_);
                            simplification::SimplificationContext simplificationContext{
                                registry_, mathematics_, angleSemantics_};
                            simplificationContext.predefinedSymbols = &symbolRegistry_;
                            dispatched = simplification::Simplifier{}.simplify(
                                dispatched, simplificationContext);
                        }

                        consumeGeneratedExpression(dispatched);
                        results.push_back(std::move(dispatched));
                    },
                    [&](const FinishInputReplayTask&) {
                        replayedInputs_.pop_back();
                    },
                    [&](const IfConditionTask& current) {
                        std::vector<expression::Expr> conditionResult = takeResults(results, 1);
                        expression::Expr condition = conditionResult.front();
                        const expression::CallExpr& call = current.expression.asCall();

                        if (condition.isBoolean()) {
                            tasks.emplace_back(EvaluateTask{
                                call.arguments[condition.asBoolean() ? 1 : 2],
                                current.origins,
                                current.childDepth
                            });
                            return;
                        }

                        // 真偽未確定の記号命題だけはIf式のまま保持する。
                        if (isBooleanExpression(condition)) {
                            results.push_back(expression::Expr::call(
                                call.head,
                                {std::move(condition), call.arguments[1], call.arguments[2]}));
                            return;
                        }

                        if (current.origins) {
                            if (const auto origin = current.origins->find(call.arguments[0]))
                                error::throwCalcError(
                                    error::CalcErrorType::Type,
                                    "If condition must evaluate to True or False",
                                    *origin);
                        }

                        error::throwCalcError(
                            error::CalcErrorType::Type,
                            "If condition must evaluate to True or False");
                    },
                    [&](const CasesConditionTask& current) {
                        std::vector<expression::Expr> conditionResult = takeResults(results, 1);
                        expression::Expr condition = conditionResult.front();
                        const expression::CallExpr& call = current.expression.asCall();
                        if (current.branchIndex >= call.arguments.size())
                            error::throwCalcError(
                                error::CalcErrorType::Internal,
                                "cases branch index is out of range");
                        const expression::Expr& branchExpression = call.arguments[current.branchIndex];
                        if (!branchExpression.isCall()
                            || !branchExpression.asCall().head.sameIdentity(
                                registry_.symbol(BuiltinId::CaseBranch))
                            || branchExpression.asCall().arguments.size() != 2)
                            error::throwCalcError(
                                error::CalcErrorType::Internal,
                                "cases condition task references an invalid branch");
                        const auto& branch = branchExpression.asCall().arguments;

                        if (condition.isBoolean()) {
                            if (condition.asBoolean()) {
                                tasks.emplace_back(EvaluateTask{
                                    branch[0], current.origins, current.childDepth});
                                return;
                            }

                            const std::size_t next = current.branchIndex + 1;
                            if (next >= call.arguments.size()) {
                                const auto* indeterminate = symbolRegistry_.find(
                                    symbols::PredefinedSymbolId::Indeterminate);
                                if (!indeterminate)
                                    error::throwCalcError(
                                        error::CalcErrorType::Internal,
                                        "Indeterminate symbol is not registered");
                                results.emplace_back(indeterminate->symbol);
                                return;
                            }
                            const expression::Expr& nextExpression = call.arguments[next];
                            if (!nextExpression.isCall()
                                || !nextExpression.asCall().head.sameIdentity(
                                    registry_.symbol(BuiltinId::CaseBranch))
                                || nextExpression.asCall().arguments.empty()
                                || nextExpression.asCall().arguments.size() > 2)
                                error::throwCalcError(
                                    error::CalcErrorType::Type,
                                    "cases contains an invalid branch");
                            const auto& nextBranch = nextExpression.asCall().arguments;
                            if (nextBranch.size() == 1) {
                                tasks.emplace_back(EvaluateTask{
                                    nextBranch[0], current.origins, current.childDepth});
                                return;
                            }
                            tasks.emplace_back(CasesConditionTask{
                                current.expression, next, current.origins, current.childDepth});
                            tasks.emplace_back(EvaluateTask{
                                nextBranch[1], current.origins, current.childDepth});
                            return;
                        }

                        if (isBooleanExpression(condition)) {
                            std::vector<expression::Expr> remaining;
                            remaining.reserve(call.arguments.size() - current.branchIndex);
                            remaining.push_back(expression::Expr::call(
                                registry_.symbol(BuiltinId::CaseBranch),
                                {branch[0], std::move(condition)}));
                            for (std::size_t i = current.branchIndex + 1;
                                 i < call.arguments.size(); ++i)
                                remaining.push_back(call.arguments[i]);
                            results.push_back(expression::Expr::call(
                                call.head, std::move(remaining)));
                            return;
                        }

                        error::throwCalcError(
                            error::CalcErrorType::Type,
                            "cases condition must evaluate to True or False");
                    },
                    [&](const EnterUserFunctionTask& current) {
                        const expression::CallExpr& call = current.expression.asCall();
                        std::vector<expression::Expr> arguments = takeResults(results, call.arguments.size());
                        const ActiveFunctionCall activeCall{current.definition->name, arguments};

                        const auto duplicate = std::find_if(
                            activeUserFunctions_.begin(),
                            activeUserFunctions_.end(),
                            [&](const ActiveUserFunctionFrame& frame) {
                                return frame.call == activeCall;
                            });
                        if (duplicate != activeUserFunctions_.end())
                            error::throwCalcError(
                                error::CalcErrorType::Evaluation,
                                "Cyclic function call: " + current.definition->name.name());

                        environment_.pushScope();
                        for (std::size_t i = 0; i < current.definition->parameters.size(); ++i)
                            environment_.setLocal(current.definition->parameters[i], arguments[i]);

                        std::optional<source::SourceReference> callOrigin;
                        if (current.origins)
                            callOrigin = current.origins->find(current.expression);

                        activeUserFunctions_.push_back(ActiveUserFunctionFrame{
                            activeCall,
                            current.definition,
                            std::move(callOrigin), {}
                        });

                        tasks.emplace_back(FinishUserFunctionTask{});
                        tasks.emplace_back(EvaluateTask{
                            current.definition->body,
                            &current.definition->origins,
                            current.childDepth
                        });
                    },
                    [&](const FinishUserFunctionTask&) {
                        if (activeUserFunctions_.empty() || environment_.localDepth() <= initialLocalDepth)
                            error::throwCalcError(
                                error::CalcErrorType::Internal,
                                "User-function evaluation stack is inconsistent");

                        restoreUserFunctionBinderNames(results.back(), activeUserFunctions_.back().heldBinderNames);
                        environment_.popScope();
                        activeUserFunctions_.pop_back();
                    },
                    [&](const RestoreBinderNamesTask& current) {
                        restoreUserFunctionBinderNames(results.back(), current.renamings);
                    },
                    [&](MapEntryTask& current) {
                        tasks.emplace_back(EndMapEntryTask{std::move(current.path), std::move(current.origin)});
                        tasks.emplace_back(std::move(current.call));
                    },
                    [&](const EndMapEntryTask&) {},
                    [&](const FinishTableSequenceTask&) {},
                    [&](const BeginLocalScopeTask& current) {
                        environment_.pushScope();
                        environment_.setLocal(current.symbol, current.value);
                        tasks.emplace_back(EndLocalScopeTask{current.symbol, current.value, current.origin, current.index});
                        tasks.emplace_back(current.body);
                    },
                    [&](const EndLocalScopeTask&) {
                        if (environment_.localDepth() <= initialLocalDepth)
                            error::throwCalcError(
                                error::CalcErrorType::Internal,
                                "Local evaluation scope stack is inconsistent");
                        environment_.popScope();
                    },
                    [&](const BuildTableTask& current) {
                        expression::Expr rebuilt = expression::braceValue(
                            takeResults(results, current.elementCount));
                        consumeGeneratedExpression(rebuilt);
                        results.push_back(std::move(rebuilt));
                    },
                    [&](const BeginNumericalApproximationTask& current) {
                        constexpr std::size_t defaultPrecisionDigits = 16;
                        const expression::CallExpr& call = current.expression.asCall();
                        std::size_t precisionDigits = defaultPrecisionDigits;

                        if (call.arguments.size() == 2) {
                            std::vector<expression::Expr> precisionResult = takeResults(results, 1);
                            const auto requestedDigits = positiveSizeValue(precisionResult.front());
                            if (!requestedDigits) {
                                if (const auto origin = current.origins
                                    ? current.origins->find(call.arguments[1])
                                    : std::nullopt)
                                    error::throwCalcError(
                                        error::CalcErrorType::Type,
                                        "N precision must be a positive integer",
                                        *origin);
                                error::throwCalcError(
                                    error::CalcErrorType::Type,
                                    "N precision must be a positive integer");
                            }
                            precisionDigits = *requestedDigits;
                        }
                        if (EvaluationBudget* budget = currentEvaluationBudget())
                            budget->checkRequestedPrecisionDigits(precisionDigits);

                        std::size_t warningCountBefore = 0;
                        if (context_ && context_->diagnostics)
                            warningCountBefore = static_cast<std::size_t>(std::count_if(
                                context_->diagnostics->begin(), context_->diagnostics->end(),
                                [](const EvaluationDiagnostic& diagnostic) {
                                    return diagnostic.severity == DiagnosticSeverity::Warning;
                                }));

                        approximationContexts_.emplace_back(precisionDigits);
                        tasks.emplace_back(FinishNumericalApproximationTask{
                            precisionDigits, warningCountBefore});
                        tasks.emplace_back(EvaluateTask{
                            call.arguments.front(),
                            current.origins,
                            current.childDepth
                        });
                    },
                    [&](const FinishNumericalApproximationTask& current) {
                        if (approximationContexts_.empty())
                            error::throwCalcError(
                                error::CalcErrorType::Internal,
                                "Numerical approximation context stack is inconsistent");

                        std::size_t warningCountAfter = current.warningCountBefore;
                        if (context_ && context_->diagnostics)
                            warningCountAfter = static_cast<std::size_t>(std::count_if(
                                context_->diagnostics->begin(), context_->diagnostics->end(),
                                [](const EvaluationDiagnostic& diagnostic) {
                                    return diagnostic.severity == DiagnosticSeverity::Warning;
                                }));

                        std::vector<expression::Expr> valueResult = takeResults(results, 1);
                        expression::Expr approximated = finalizeNumericalApproximation(
                            valueResult.front(), current.precisionDigits,
                            warningCountAfter == current.warningCountBefore);
                        approximationContexts_.pop_back();
                        consumeGeneratedExpression(approximated);
                        results.push_back(std::move(approximated));
                    }
                }, task);
            }
            catch (error::CalcError& exception) {
                if (const auto origin = findOrigin(source))
                    exception.attachSourceIfMissing(*origin);
                throw;
            }
            catch (const std::domain_error& exception) {
                if (const auto origin = findOrigin(source))
                    error::throwCalcError(error::CalcErrorType::Domain, exception.what(), *origin);
                error::throwCalcError(error::CalcErrorType::Domain, exception.what());
            }
            catch (const std::overflow_error& exception) {
                if (const auto origin = findOrigin(source))
                    error::throwCalcError(error::CalcErrorType::Overflow, exception.what(), *origin);
                error::throwCalcError(error::CalcErrorType::Overflow, exception.what());
            }
            catch (const std::length_error& exception) {
                if (const auto origin = findOrigin(source))
                    error::throwCalcError(error::CalcErrorType::Overflow, exception.what(), *origin);
                error::throwCalcError(error::CalcErrorType::Overflow, exception.what());
            }
            catch (const std::invalid_argument& exception) {
                if (const auto origin = findOrigin(source))
                    error::throwCalcError(error::CalcErrorType::Type, exception.what(), *origin);
                error::throwCalcError(error::CalcErrorType::Type, exception.what());
            }
        }

        if (results.size() != 1)
            error::throwCalcError(
                error::CalcErrorType::Internal,
                "Evaluation result stack did not finish with one value");
        if (environment_.localDepth() != initialLocalDepth)
            error::throwCalcError(
                error::CalcErrorType::Internal,
                "Evaluation left local scopes active");

        expression::Expr result = results.back();
        cleanup();
        return result;
    }
    catch (error::CalcError& exception) {
        for (auto it = tasks.rbegin(); it != tasks.rend(); ++it) {
            if (const auto* binder = std::get_if<RestoreBinderNamesTask>(&*it); binder && binder->origin)
                exception.attachSourceIfMissing(*binder->origin);
            if (const auto* entry = std::get_if<EndMapEntryTask>(&*it); entry && entry->origin) {
                std::string path;
                for (const auto i : entry->path)
                    path += (path.empty() ? "" : ",") + std::to_string(i);
                exception.addTrace("While mapping at zero-based index {" + path + "}", *entry->origin);
            }
            if (const auto* entry = std::get_if<EndLocalScopeTask>(&*it); entry && entry->origin) {
                const auto binding = entry->value.isNumber()
                    ? " (" + entry->symbol.name() + "=" + formatting::formatExpr(entry->value) + ")" : "";
                exception.addTrace("While evaluating table entry " + std::to_string(entry->index)
                    + binding, *entry->origin);
            }
        }
        // 函数本体由来のエラーへ、内側から外側の呼出元を付加する。
        if (!activeUserFunctions_.empty()) {
            if (exception.document())
                exception.setSourceLabel("Defined at");

            for (auto iterator = activeUserFunctions_.rbegin();
                iterator != activeUserFunctions_.rend()
                    - static_cast<std::ptrdiff_t>(previousFunctionSize); ++iterator) {
                if (iterator->callOrigin)
                    exception.addTrace("Called from", *iterator->callOrigin);
            }
        }

        cleanup();
        throw;
    }
    catch (...) {
        cleanup();
        throw;
    }
}

expression::Expr Evaluator::evaluateSet(
    std::span<const expression::Expr> arguments) {
    if (!arguments.front().isSymbol())
        error::throwCalcError(
            error::CalcErrorType::Type,
            "Set requires a symbol as its first argument");

    const expression::Symbol symbol = arguments.front().asSymbol();
    if (registry_.contains(symbol))
        error::throwCalcError(
            error::CalcErrorType::Name,
            "Cannot assign to builtin function name: " + symbol.name());
    if (symbolRegistry_.isProtected(symbol))
        error::throwCalcError(
            error::CalcErrorType::Name,
            "Cannot assign to protected symbol: " + symbol.name());

    const expression::Expr value = arguments.back();
    std::optional<expression::Expr> previous;
    if (!environment_.containsLocal(symbol))
        if (const expression::Expr* existing = environment_.find(symbol))
            previous = *existing;

    environment_.assign(symbol, value);
    if (context_ && context_->definitionsChanged)
        *context_->definitionsChanged = true;
    if (previous && *previous != value)
        emitInfo("definition::redefined", symbol.name() + " redefined", *previous);
    return value;
}

expression::Expr Evaluator::evaluateSetDelayed(
    const expression::CallExpr& call,
    std::span<const expression::Expr> arguments) {
    if (!userFunctions_)
        error::throwCalcError(
            error::CalcErrorType::Evaluation,
            "User-function definitions are not available in this evaluator");

    const expression::Expr& signatureExpression = arguments.front();
    if (!signatureExpression.isCall()
        || signatureExpression.asCall().head.view() != builtins::names::functionSignature)
        error::throwCalcError(
            error::CalcErrorType::Type,
            "SetDelayed requires a function signature as its first argument");

    const expression::CallExpr& signature = signatureExpression.asCall();
    if (signature.arguments.empty() || !signature.arguments.front().isSymbol())
        error::throwCalcError(
            error::CalcErrorType::Type,
            "Function signature is invalid");

    const expression::Symbol name = signature.arguments.front().asSymbol();
    if (registry_.contains(name))
        error::throwCalcError(
            error::CalcErrorType::Name,
            "Cannot redefine builtin function: " + name.name());
    if (symbolRegistry_.isProtected(name))
        error::throwCalcError(
            error::CalcErrorType::Name,
            "Cannot define a function with a protected symbol name: " + name.name());

    std::vector<expression::Symbol> parameters;
    parameters.reserve(signature.arguments.size() - 1);
    for (std::size_t i = 1; i < signature.arguments.size(); ++i) {
        if (!signature.arguments[i].isSymbol())
            error::throwCalcError(
                error::CalcErrorType::Type,
                "Function parameters must be symbols");
        parameters.push_back(signature.arguments[i].asSymbol());
    }

    expression::OriginMap definitionOrigins;
    if (origins_)
        definitionOrigins = *origins_;

    std::optional<expression::Expr> previousDefinition;
    if (const UserFunctionDefinition* previous = userFunctions_->find(name, parameters.size())) {
        std::vector<expression::Expr> signatureArguments;
        signatureArguments.reserve(previous->parameters.size() + 1);
        signatureArguments.emplace_back(previous->name);
        for (const expression::Symbol& parameter : previous->parameters)
            signatureArguments.emplace_back(parameter);
        previousDefinition = expression::Expr::call(
            expression::Symbol{builtins::names::setDelayed},
            {expression::Expr::call(
                expression::Symbol{builtins::names::functionSignature},
                std::move(signatureArguments)), previous->body});
    }

    userFunctions_->define(UserFunctionDefinition{
        name,
        std::move(parameters),
        arguments.back(),
        std::move(definitionOrigins)
    });

    if (context_ && context_->definitionsChanged)
        *context_->definitionsChanged = true;
    if (previousDefinition)
        emitInfo("definition::redefined", name.name() + " redefined", *previousDefinition);

    // 定義内容を確認できるよう、現段階ではSetDelayed式自身を返す。
    return expression::Expr::call(call.head, call.arguments);
}

expression::Expr Evaluator::evaluateHistory(
    std::span<const expression::Expr> arguments) {
    const auto depth = positiveSizeValue(arguments.front());
    if (!depth)
        error::throwCalcError(
            error::CalcErrorType::Type,
            "History depth must be a positive integer");
    if (!context_ || *depth > context_->history.size())
        error::throwCalcError(
            error::CalcErrorType::Evaluation,
            "History entry is not available at depth " + std::to_string(*depth));

    return context_->history[context_->history.size() - *depth];
}

std::size_t Evaluator::inputHistoryNumber(const expression::Expr& argument) const {
    const auto index = historyIndexValue(argument);
    if (!index)
        error::throwCalcError(error::CalcErrorType::Type, "In index must be a non-zero integer");
    if (!context_)
        error::throwCalcError(error::CalcErrorType::Evaluation, "Session history is not available");

    // Relative references inside a replay point to the input preceding that saved line.
    const auto current = replayedInputs_.empty() ? context_->inputs.size() : replayedInputs_.back();
    if (index->relative && index->magnitude >= current)
        error::throwCalcError(error::CalcErrorType::Evaluation,
            "Input entry is not available at relative index -" + std::to_string(index->magnitude));
    const auto number = index->relative ? current - index->magnitude : index->magnitude;
    if (number == context_->inputs.size())
        error::throwCalcError(error::CalcErrorType::Evaluation,
            "In cannot reference the input currently being evaluated");
    if (number > context_->inputs.size() || !context_->inputs[number - 1])
        error::throwCalcError(error::CalcErrorType::Evaluation,
            "Input entry is not available at index " + std::to_string(number));
    if (std::find(replayedInputs_.begin(), replayedInputs_.end(), number) != replayedInputs_.end())
        error::throwCalcError(error::CalcErrorType::Evaluation,
            "Cyclic input history reference: In[" + std::to_string(number) + "]");
    return number;
}

expression::Expr Evaluator::evaluateOutputHistory(const expression::Expr& argument) const {
    const auto index = historyIndexValue(argument);
    if (!index)
        error::throwCalcError(error::CalcErrorType::Type, "Out index must be a non-zero integer");
    if (!context_)
        error::throwCalcError(error::CalcErrorType::Evaluation, "Session history is not available");
    if (index->relative) {
        if (index->magnitude > context_->history.size())
            error::throwCalcError(error::CalcErrorType::Evaluation,
                "Output entry is not available at relative index -" + std::to_string(index->magnitude));
        return context_->history[context_->history.size() - index->magnitude];
    }
    if (index->magnitude > context_->outputs.size() || !context_->outputs[index->magnitude - 1])
        error::throwCalcError(error::CalcErrorType::Evaluation,
            "Output entry is not available at index " + std::to_string(index->magnitude));
    return *context_->outputs[index->magnitude - 1];
}

void Evaluator::emitWarning(std::string_view code, std::string message) {
    if (!context_ || !context_->diagnostics)
        return;

    const auto duplicate = std::find_if(
        context_->diagnostics->begin(), context_->diagnostics->end(),
        [&](const EvaluationDiagnostic& diagnostic) {
            return diagnostic.severity == DiagnosticSeverity::Warning
                && diagnostic.code == code && diagnostic.message == message;
        });
    if (duplicate != context_->diagnostics->end())
        return;

    context_->diagnostics->push_back(EvaluationDiagnostic{
        DiagnosticSeverity::Warning, std::string{code}, std::move(message), std::nullopt});
}

void Evaluator::emitInfo(
    std::string_view code,
    std::string message,
    std::optional<expression::Expr> previousExpression) {
    if (!context_ || !context_->diagnostics)
        return;
    context_->diagnostics->push_back(EvaluationDiagnostic{
        DiagnosticSeverity::Info, std::string{code}, std::move(message),
        std::move(previousExpression)});
}

expression::Expr Evaluator::evaluateDefinitions() const {
    std::vector<expression::Expr> definitions;
    for (const auto& [symbol, value] : environment_.definitions())
        definitions.push_back(expression::Expr::call(
            registry_.symbol(BuiltinId::Set),
            {expression::Expr{symbol}, value}));

    if (userFunctions_) {
        for (const UserFunctionDefinition& definition : userFunctions_->definitions()) {
            std::vector<expression::Expr> signatureArguments;
            signatureArguments.reserve(definition.parameters.size() + 1);
            signatureArguments.emplace_back(definition.name);
            for (const expression::Symbol& parameter : definition.parameters)
                signatureArguments.emplace_back(parameter);
            definitions.push_back(expression::Expr::call(
                registry_.symbol(BuiltinId::SetDelayed),
                {expression::Expr::call(
                    expression::Symbol{builtins::names::functionSignature},
                    std::move(signatureArguments)), definition.body}));
        }
    }

    const std::size_t count = definitions.size();
    return expression::Expr::array({count}, std::move(definitions));
}

expression::Expr Evaluator::evaluateUndefine(std::span<const expression::Expr> arguments) {
    for (const expression::Expr& argument : arguments) {
        if (!argument.isSymbol())
            error::throwCalcError(error::CalcErrorType::Type, "UnDef expects symbol arguments");
        const expression::Symbol symbol = argument.asSymbol();
        if (registry_.contains(symbol) || symbolRegistry_.isProtected(symbol))
            error::throwCalcError(
                error::CalcErrorType::Name,
                "Cannot undefine protected symbol: " + symbol.name());
    }

    std::size_t changed = 0;
    for (const expression::Expr& argument : arguments) {
        const auto& symbol = argument.asSymbol();
        const bool removedVariable = environment_.erase(symbol);
        const bool removedFunction = userFunctions_ && userFunctions_->erase(symbol);
        if (removedVariable || removedFunction)
            ++changed;
    }

    if (changed != 0 && context_ && context_->definitionsChanged)
        *context_->definitionsChanged = true;
    return expression::Expr{numeric::Number{numeric::BigInt::parse(std::to_string(changed))}};
}

expression::Expr Evaluator::finalizeNumericalApproximation(
    const expression::Expr& value,
    std::size_t precisionDigits,
    bool warnOnFailure) {
    // free symbolを含む式は「数値化失敗」ではなく部分数値化の対象である。
    // protected constant/domainはfree symbolに数えず，ユーザー未知量だけを検出する。
    std::function<bool(const expression::Expr&)> containsUnknownSymbol;
    containsUnknownSymbol = [&](const expression::Expr& current) -> bool {
        if (current.isSymbol()) {
            const auto& symbol = current.asSymbol();
            return !symbolRegistry_.contains(symbol)
                && !registry_.contains(symbol)
                && mathematics_.findConstant(symbol) == nullptr;
        }
        if (current.isCall()) {
            for (const auto& argument : current.asCall().arguments)
                if (containsUnknownSymbol(argument))
                    return true;
            return false;
        }
        if (current.isArray()) {
            for (std::size_t i = 0; i < current.asArray().size(); ++i)
                if (containsUnknownSymbol(current.asArray().element(i)))
                    return true;
            return false;
        }
        if (current.isList()) {
            for (const auto& element : current.asList().elements)
                if (containsUnknownSymbol(element))
                    return true;
        }
        return false;
    };

    // InformationEnclosureの幅が有限precision入力そのものに由来するかを判別する。
    // exact式でも有限working precisionでは一時的にbranch cutを跨ぎ得るため，
    // その場合はInputInformation例外を即停止条件にせずguard増加で再試行する。
    std::function<bool(const expression::Expr&)> containsFinitePrecisionInput;
    containsFinitePrecisionInput = [&](const expression::Expr& current) -> bool {
        if (current.isDecimalApproximation() || current.isComplexDecimalApproximation())
            return true;
        if (current.isCall()) {
            const auto& call = current.asCall();
            if (const auto* definition = registry_.find(call.head);
                definition && definition->id == BuiltinId::NumericalApproximation)
                return true;
            for (const auto& argument : call.arguments)
                if (containsFinitePrecisionInput(argument))
                    return true;
            return false;
        }
        if (current.isArray()) {
            for (std::size_t i = 0; i < current.asArray().size(); ++i)
                if (containsFinitePrecisionInput(current.asArray().element(i)))
                    return true;
            return false;
        }
        if (current.isList()) {
            for (const auto& element : current.asList().elements)
                if (containsFinitePrecisionInput(element))
                    return true;
        }
        return false;
    };

    // Nはscalarだけでなく配列・SolutionSet・一般symbolic expressionへ部分的に作用する。
    // whole-expressionのcertificationを最優先し，失敗したときだけnumeric subpart traversalへ落とす。
    std::function<expression::Expr(const expression::Expr&, bool, bool)> approximate;
    const auto approximateScalar = [&](
        const expression::Expr& current,
        bool allowWarning,
        bool preserveExactInteger) -> expression::Expr {
        // precision-aware builtinが既に近似値を返した場合、外側Nがより低い桁を要求するなら
        // certified enclosureから安全に丸め直す。より高い桁は元情報以上に増やせないため保持する。
        if (current.isDecimalApproximation())
            return expression::Expr{reduceApproximationPrecision(
                current.asDecimalApproximation(), precisionDigits)};
        if (current.isComplexDecimalApproximation())
            return reduceApproximationPrecision(
                current.asComplexDecimalApproximation(), precisionDigits);

        // Boolean/StringやInfinity・domain symbol・自由変数は数値ではないため，Nの失敗ではない。
        // Pi/E/PhiのようなMathRegistry定数だけは後段のcertified evaluatorへ送る。
        if (current.isBoolean() || current.isString())
            return current;
        if (current.isSymbol() && mathematics_.findConstant(current.asSymbol()) == nullptr)
            return current;

        if (current.isArray()) {
            const auto& array = current.asArray();
            if (array.storageKind() == expression::ArrayStorageKind::DecimalApproximation) {
                std::vector<numeric::DecimalApproximation> values;
                values.reserve(array.size());
                for (std::size_t i = 0; i < array.size(); ++i)
                    values.push_back(reduceApproximationPrecision(array.decimalAt(i), precisionDigits));
                return expression::Expr::decimalArray(array.shape, std::move(values));
            }
            if (array.storageKind() == expression::ArrayStorageKind::ComplexDecimalApproximation) {
                std::vector<numeric::ComplexDecimalApproximation> values;
                values.reserve(array.size());
                for (std::size_t i = 0; i < array.size(); ++i) {
                    const expression::Expr reduced = reduceApproximationPrecision(
                        array.complexDecimalAt(i), precisionDigits);
                    values.push_back(reduced.asComplexDecimalApproximation());
                }
                return expression::Expr::complexDecimalArray(array.shape, std::move(values));
            }
            std::vector<expression::Expr> elements;
            elements.reserve(array.size());
            for (std::size_t i = 0; i < array.size(); ++i)
                elements.push_back(approximate(array.element(i), allowWarning, false));
            return expression::rebuildEvaluatedArray(array.shape, std::move(elements));
        }
        if (current.isList()) {
            const auto& list = current.asList();
            std::vector<expression::Expr> elements;
            elements.reserve(list.elements.size());
            for (const expression::Expr& element : list.elements)
                elements.push_back(approximate(element, allowWarning, false));
            return expression::braceValue(std::move(elements));
        }

        // SolutionSetは未知変数を数値化せず，各bindingの右辺だけへNを作用させる。
        // 数値化できないparameterized solutionはexactのまま保持するため，binding内部の失敗は警告しない。
        if (current.isSolutionSet()) {
            const solver::SolutionSet& solutions = current.asSolutionSet();
            std::vector<solver::SolverVariable> variables{
                solutions.variables().begin(), solutions.variables().end()};

            const auto approximateBranch = [&](const solver::SolutionBranch& source) {
                solver::SolutionBranch result = source;
                for (solver::SolutionBinding& binding : result.bindings)
                    binding.value = approximate(binding.value, false, false);
                return result;
            };

            solver::SolutionSet transformed = [&]() {
                switch (solutions.kind()) {
                case solver::SolutionSetKind::Empty:
                    return solver::SolutionSet::empty(std::move(variables));
                case solver::SolutionSetKind::Finite: {
                    std::vector<solver::SolutionBranch> branches;
                    branches.reserve(solutions.branches().size());
                    for (const solver::SolutionBranch& branch : solutions.branches())
                        branches.push_back(approximateBranch(branch));
                    return solver::SolutionSet::finite(std::move(variables), std::move(branches));
                }
                case solver::SolutionSetKind::Universal:
                    return solver::SolutionSet::universal(
                        std::move(variables), solutions.conditions());
                case solver::SolutionSetKind::Conditional: {
                    std::vector<solver::SolutionCase> cases{
                        solutions.cases().begin(), solutions.cases().end()};
                    for (solver::SolutionCase& solutionCase : cases) {
                        if (solutionCase.outcome != solver::SolutionSetKind::Finite)
                            continue;
                        for (solver::SolutionBranch& branch : solutionCase.branches)
                            branch = approximateBranch(branch);
                    }
                    return solver::SolutionSet::conditional(std::move(variables), std::move(cases));
                }
                case solver::SolutionSetKind::Unresolved:
                    return solver::SolutionSet::unresolved(
                        std::move(variables), solutions.conditions());
                }
                throw std::logic_error("Unknown SolutionSet kind");
            }();

            if (solutions.kind() == solver::SolutionSetKind::Finite
                || solutions.kind() == solver::SolutionSetKind::Conditional)
                transformed = transformed.withAdditionalConditions(solutions.conditions());
            return expression::Expr::solutionSet(std::move(transformed));
        }

        // SeriesDataの指数格子metadataは構造情報なのでexact整数のまま保持する。
        // centerと係数だけへNを作用させ，変換後もparseSeriesData可能な形を維持する。
        if (const auto series = symbolic::parseSeriesData(current, registry_)) {
            symbolic::SeriesData transformed = *series;
            transformed.center = approximate(transformed.center, false, false);
            for (expression::Expr& coefficient : transformed.coefficients)
                coefficient = approximate(coefficient, false, false);
            for (auto& layer : transformed.logarithmicCoefficients)
                for (expression::Expr& coefficient : layer)
                    coefficient = approximate(coefficient, false, false);
            return symbolic::makeSeriesData(std::move(transformed), registry_);
        }

        // casesは条件をexactのまま保持し，各branchの値だけへNを作用させる。
        if (current.isCall()
            && current.asCall().head.sameIdentity(registry_.symbol(BuiltinId::Cases))) {
            std::vector<expression::Expr> branches;
            branches.reserve(current.asCall().arguments.size());
            for (const expression::Expr& branchExpression : current.asCall().arguments) {
                if (!branchExpression.isCall()
                    || !branchExpression.asCall().head.sameIdentity(
                        registry_.symbol(BuiltinId::CaseBranch))
                    || branchExpression.asCall().arguments.empty()
                    || branchExpression.asCall().arguments.size() > 2)
                    return current;
                const auto& branch = branchExpression.asCall().arguments;
                std::vector<expression::Expr> branchArguments{
                    approximate(branch[0], false, false)};
                if (branch.size() == 2)
                    branchArguments.push_back(branch[1]);
                branches.push_back(expression::Expr::call(
                    registry_.symbol(BuiltinId::CaseBranch), std::move(branchArguments)));
            }
            return expression::Expr::call(
                registry_.symbol(BuiltinId::Cases), std::move(branches));
        }

        // UnitAppliedは単位文字列そのものを数値化せず、値の部分だけへNを作用させる。
        // arg等が返す明示Radも、この経路で近似値と単位を両立できる。
        if (current.isCall()) {
            const auto& currentCall = current.asCall();
            const auto* definition = registry_.find(currentCall.head);
            if (definition && definition->id == BuiltinId::UnitApplied
                && currentCall.arguments.size() == 2 && currentCall.arguments[1].isString()) {
                return expression::Expr::call(currentCall.head, {
                    approximate(currentCall.arguments[0], allowWarning, false),
                    currentCall.arguments[1]
                });
            }
        }

        // symbolic callを部分数値化するとき，exact integerは係数だけでなく指数・branch番号・
        // 個数などの構造parameterにも使われる。意味を2.0へ変えないようatomのまま保持する。
        // N[2,p]のように値そのものを要求された場合は従来どおりapproximationへ変換する。
        if (current.isNumber() && preserveExactInteger) {
            const numeric::Number& number = current.asNumber();
            if (number.isReal() && number.asReal().isInteger())
                return current;
        }

        // exactなNumberだけは区間算法へ送る必要がない。有限小数なら必要最小桁で表示し、
        // 循環小数だけ要求桁へ丸めるという従来のNの表示規則を保つ。
        if (current.isNumber()) {
            const numeric::Number& number = current.asNumber();
            if (number.isReal())
                return expression::Expr{numeric::DecimalApproximation::fromRealSignificant(
                    number.asReal(), precisionDigits)};

            const auto& complex = number.asComplex();
            return expression::Expr{numeric::ComplexDecimalApproximation::fromComponents(
                numeric::DecimalApproximation::fromRealSignificant(complex.real, precisionDigits),
                numeric::DecimalApproximation::fromRealSignificant(complex.imaginary, precisionDigits),
                complex.real.isZero(),
                complex.imaginary.isZero())};
        }

        approximation::CertifiedEvaluator certified{registry_, mathematics_, angleSemantics_};
        approximation::ApproximationContext context{precisionDigits};
        std::string lastPrecisionFailure;
        for (std::size_t refinement = 0;
             refinement < maximumNumericalApproximationRefinements;
             ++refinement) {
            consumeEvaluationBudget(EvaluationResource::CertifiedRefinement);
            try {
                const std::size_t bits = context.workingBinaryBits();
                // finite-precision入力を含む式では，値そのもののCertifiedEnclosureより先に
                // InformationEnclosureでdomain/branchを検査する。exact入力だけなら両者は
                // 同一なので，重い特殊函数を二度評価せずCertifiedEnclosureをそのまま再利用する。
                const bool finitePrecisionInput = containsFinitePrecisionInput(current);
                std::optional<approximation::CertifiedValue> information;
                if (finitePrecisionInput)
                    information = certified.enclose(
                        current, bits, approximation::CertifiedEvaluator::EnclosureKind::Information);
                const auto enclosed = certified.enclose(
                    current, bits, approximation::CertifiedEvaluator::EnclosureKind::Certified);
                if (!finitePrecisionInput && enclosed)
                    information = *enclosed;
                if (!enclosed || !information) {
                    // whole expressionをcertifyできない場合だけ，通常評価型のcallのnumeric subpartへNを作用させる。
                    // HoldAll/HoldFirst系は変数指定やiterator等の構文的引数を持つため勝手に書き換えない。
                    if (current.isCall()) {
                        const auto& call = current.asCall();
                        const auto* definition = registry_.find(call.head);
                        const bool structural = !definition
                            || definition->argumentEvaluation == ArgumentEvaluation::All;
                        if (structural) {
                            std::vector<expression::Expr> arguments;
                            arguments.reserve(call.arguments.size());
                            bool changed = false;
                            for (const auto& argument : call.arguments) {
                                expression::Expr transformed = approximate(argument, false, true);
                                changed = changed || !(transformed == argument);
                                arguments.push_back(std::move(transformed));
                            }
                            if (changed) {
                                expression::Expr rebuilt =
                                    expression::Expr::rebuildCall(call, std::move(arguments));
                                // numeric childだけが変わっても，親が閉じた未対応式のままなら
                                // 「部分的に何か変わった」ことを成功扱いしない。再度whole-expressionを試し，
                                // free symbolがなければ最終的に適切なN warningへ落とす。
                                return approximate(rebuilt, allowWarning, preserveExactInteger);
                            }
                        }
                    }

                    // 自由記号を含む式はpartial Nとして正常に保持する。完全に数値閉包なのに
                    // backendが値を作れない場合だけgeneric warningを出す。
                    if (allowWarning && !containsUnknownSymbol(current))
                        emitWarning("N::unevaluated",
                            "N could not certify a numerical value for part of the expression; it remains unevaluated");
                    return current;
                }
                const auto decimal = finitePrecisionInput
                    ? approximation::finalizeCertifiedApproximation(*enclosed, *information, precisionDigits)
                    : approximation::finalizeExactInputApproximation(*enclosed, precisionDigits);
                if (decimal) {
                    // 大きい項の相殺により，厳密な式の区間が一時的に零をまたぐことがある。
                    // 零中心の表示だけでは不十分なので，要求された絶対精度に達するまで精密化する。
                    // 有限精度の入力情報は精密化できない。
                    const bool inaccurateZero = !finitePrecisionInput && (
                        (decimal->isDecimalApproximation()
                            && decimal->asDecimalApproximation().displayedValue().isZero()
                            && numeric::accuracyDigits(decimal->asDecimalApproximation()) < precisionDigits)
                        || (decimal->isComplexDecimalApproximation()
                            && decimal->asComplexDecimalApproximation().real().displayedValue().isZero()
                            && decimal->asComplexDecimalApproximation().imaginary().displayedValue().isZero()
                            && numeric::accuracyDigits(decimal->asComplexDecimalApproximation()) < precisionDigits));
                    if (!inaccurateZero) return *decimal;
                    lastPrecisionFailure = "cancellation leaves insufficient absolute accuracy near zero";
                }
            }
            catch (const approximation::CertifiedBackendUnsupported& exception) {
                if (allowWarning)
                    emitWarning("N::unsupported",
                        std::string{exception.what()} + "; the expression remains unevaluated");
                return current;
            }
            catch (const approximation::PrecisionInsufficient& exception) {
                // 数学的domain errorではなく，現在の区間幅では分岐・非零性等を証明できない。
                // finite-precision入力自身のInformationEnclosureが原因ならguard増加では
                // 改善しないため，局所retryを即座に終了する。
                lastPrecisionFailure = exception.what();
                if (!exception.refinable() && containsFinitePrecisionInput(current))
                    break;
            }

            if (refinement + 1 < maximumNumericalApproximationRefinements)
                context.setGuardDigits(nextApproximationGuardDigits(context.guardDigits()));
        }

        if (allowWarning && !containsUnknownSymbol(current)) {
            std::string message =
                "N could not certify the requested decimal precision after bounded refinement";
            if (!lastPrecisionFailure.empty())
                message += ": " + lastPrecisionFailure;
            message += "; the expression remains unevaluated";
            emitWarning("N::precision", std::move(message));
        }
        return current;
    };

    approximate = [&](const expression::Expr& current, bool allowWarning, bool preserveInteger) {
        const auto operand = mathematics::splitAngleOperand(current, registry_, angleSemantics_);
        if (!operand || !operand->hasUnit)
            return approximateScalar(current, allowWarning, preserveInteger);
        const bool explicitUnit = current.asCall().head.sameIdentity(registry_.symbol(BuiltinId::UnitApplied));
        auto magnitude = approximateScalar(operand->value, allowWarning, false);
        if (explicitUnit || magnitude.isDecimalApproximation() || magnitude.isComplexDecimalApproximation())
            return operand->withUnit(std::move(magnitude), registry_);
        return current;
    };
    return approximate(value, warnOnFailure, false);
}

const approximation::ApproximationContext* Evaluator::currentApproximationContext() const noexcept {
    return approximationContexts_.empty() ? nullptr : &approximationContexts_.back();
}

std::optional<source::SourceReference> Evaluator::originOf(
    const expression::Expr& expression) const {
    if (!origins_)
        return std::nullopt;

    return origins_->find(expression);
}

} // namespace mmcal::evaluation
