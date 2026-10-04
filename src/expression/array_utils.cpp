// Array shapeと評価後flattenの共通処理
#include "array_utils.hpp"
#include "evaluation/evaluation_budget.hpp"
#include <algorithm>

#include <limits>
#include <stdexcept>
#include <utility>

namespace mmcal::expression {
namespace {

[[nodiscard]] bool uniformBraceShape(std::span<const Expr> elements) {
    if (elements.empty()) return true;
    const bool arrays = elements.front().isArray();
    if (elements.front().isList()) return false;
    for (const auto& element : elements) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        if (element.isList() || element.isArray() != arrays) return false;
        if (arrays && element.asArray().shape != elements.front().asArray().shape) return false;
    }
    return true;
}

[[nodiscard]] std::vector<std::size_t> commonDimensions(const Expr& value, std::size_t depth) {
    if (value.isArray()) return value.asArray().shape;
    if (!value.isList()) return {};
    if (auto* budget = evaluation::currentEvaluationBudget()) budget->checkDepth(depth);
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
    const auto& children = value.asList().elements;
    std::vector<std::size_t> result{children.size()};
    if (children.empty()) return result;
    auto prefix = commonDimensions(children.front(), depth + 1);
    for (std::size_t i = 1; i < children.size() && !prefix.empty(); ++i) {
        const auto other = commonDimensions(children[i], depth + 1);
        std::size_t shared = 0;
        while (shared < prefix.size() && shared < other.size() && prefix[shared] == other[shared]) ++shared;
        prefix.resize(shared);
    }
    result.insert(result.end(), prefix.begin(), prefix.end());
    return result;
}

} // namespace

std::size_t arrayElementCount(std::span<const std::size_t> shape) {
    if (shape.empty())
        throw std::invalid_argument("Array shape must contain at least one dimension");

    // 途中の積が桁あふれしても，零の次元があれば全体の積は零となる。
    if (std::find(shape.begin(), shape.end(), 0) != shape.end()) return 0;
    std::size_t count = 1;
    for (const std::size_t dimension : shape) {
        if (count > std::numeric_limits<std::size_t>::max() / dimension)
            throw std::length_error("Array element count exceeds the size_t range");
        count *= dimension;
    }
    return count;
}

Expr rebuildEvaluatedArray(
    std::vector<std::size_t> outerShape,
    std::vector<Expr> evaluatedElements) {
    if (arrayElementCount(outerShape) != evaluatedElements.size())
        throw std::invalid_argument("Array shape does not match the evaluated element count");
    if (evaluatedElements.empty() || uniformBraceShape(evaluatedElements))
        return Expr::array(std::move(outerShape), std::move(evaluatedElements));

    if (auto* budget = evaluation::currentEvaluationBudget())
        budget->checkDepth(outerShape.size());

    // 末端成分から上へ元の外側の軸を再構築する。不揃いな子があっても，
    // それを包む行やブロックは消さず，矩形の兄弟は通常どおり格納する。
    for (std::size_t axis = outerShape.size(); axis-- > 0;) {
        const std::size_t width = outerShape[axis];
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::DenseArrayElement,
            evaluatedElements.size());
        std::vector<Expr> parents;
        parents.reserve(evaluatedElements.size() / width);
        for (std::size_t offset = 0; offset < evaluatedElements.size(); offset += width) {
            evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
            std::vector<Expr> children;
            children.reserve(width);
            for (std::size_t i = 0; i < width; ++i)
                children.push_back(std::move(evaluatedElements[offset + i]));
            parents.push_back(braceValue(std::move(children)));
        }
        evaluatedElements = std::move(parents);
    }
    return std::move(evaluatedElements.front());
}

Expr rebuildEvaluatedArray(
    const ArrayExpr& source,
    std::span<const std::size_t> replacedIndices,
    std::vector<Expr> evaluatedElements) {
    if (replacedIndices.size() != evaluatedElements.size())
        throw std::invalid_argument("Array evaluation replacement count does not match");

    const bool changesShape = std::any_of(
        evaluatedElements.begin(), evaluatedElements.end(),
        [](const Expr& value) { return value.isArray() || value.isList(); });
    if (!changesShape)
        return Expr::array(source.replacedExpressions(replacedIndices, std::move(evaluatedElements)));

    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::DenseArrayElement, source.size());
    std::vector<Expr> materialized = source.materialize();
    for (std::size_t i = 0; i < replacedIndices.size(); ++i)
        materialized.at(replacedIndices[i]) = std::move(evaluatedElements[i]);
    return rebuildEvaluatedArray(source.shape, std::move(materialized));
}

Expr braceValue(std::vector<Expr> elements) {
    const std::size_t count = elements.size();
    if (elements.empty())
        return Expr::array({0}, {});

    if (!uniformBraceShape(elements)) return Expr::list(std::move(elements));
    return Expr::array({count}, std::move(elements));
}

std::vector<Expr> braceChildren(const Expr& expression) {
    if (expression.isList()) {
        evaluation::consumeEvaluationBudget(
            evaluation::EvaluationResource::DenseArrayElement, expression.asList().elements.size());
        return expression.asList().elements;
    }
    if (!expression.isArray())
        throw std::invalid_argument("braceChildren expects an Array or brace value");
    const auto& array = expression.asArray();
    const std::size_t count = array.shape.front();
    if (count == 0) return {}; // 子が存在しないため，未観測の後続の次元の大きさを掛け合わせない。
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::DenseArrayElement, count);
    if (array.rank() == 1)
        return array.materialize();
    std::vector<std::size_t> childShape(array.shape.begin() + 1, array.shape.end());
    const std::size_t childSize = arrayElementCount(childShape);
    std::vector<Expr> children;
    children.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
        children.push_back(Expr::array(array.sliced(childShape, i * childSize, childSize)));
    }
    return children;
}

Expr transformBraceLeaves(
    const Expr& expression, const std::function<Expr(const Expr&)>& transform,
    std::size_t depth) {
    if (auto* budget = evaluation::currentEvaluationBudget())
        budget->checkDepth(depth);
    evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
    if (expression.isArray()) {
        const auto& array = expression.asArray();
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::DenseArrayElement, array.size());
        std::vector<Expr> elements;
        elements.reserve(array.size());
        for (std::size_t i = 0; i < array.size(); ++i) {
            evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::EvaluationStep);
            elements.push_back(transform(array.element(i)));
        }
        return rebuildEvaluatedArray(array.shape, std::move(elements));
    }
    if (expression.isList()) {
        evaluation::consumeEvaluationBudget(evaluation::EvaluationResource::DenseArrayElement,
            expression.asList().elements.size());
        std::vector<Expr> elements;
        elements.reserve(expression.asList().elements.size());
        for (const auto& child : expression.asList().elements)
            elements.push_back(transformBraceLeaves(child, transform, depth + 1));
        return braceValue(std::move(elements));
    }
    return transform(expression);
}

std::vector<std::size_t> commonBraceDimensions(const Expr& expression) {
    return commonDimensions(expression, 1);
}

bool braceLiteralPreservesShape(std::span<const std::size_t> shape) noexcept {
    const auto zero = std::find(shape.begin(), shape.end(), 0);
    if (zero == shape.end()) return true;
    // 入れ子の波括弧の解析には軸ごとに複数の文法フレームを使う。空配列の情報を簡潔に表し，
    // 表示と再解析の往復で既定の深さを超えないようにする。
    constexpr std::size_t maximumEmptyBraceDepth = 64;
    if (zero + 1 != shape.end() || shape.size() > maximumEmptyBraceDepth) return false;
    // 空配列は成分を確保せず巨大な外側の次元を持てる。何十億もの{}へ展開せず，表示の量を制限し，
    // 再解析できる形式を維持する。
    constexpr std::size_t maximumEmptyBraces = 4096;
    std::size_t total = 1;
    std::size_t levelCount = 1;
    for (auto axis = shape.begin(); axis != zero; ++axis) {
        if (levelCount > (maximumEmptyBraces - total) / *axis) return false;
        levelCount *= *axis;
        total += levelCount;
    }
    return true;
}

} // namespace mmcal::expression
