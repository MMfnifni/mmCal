#pragma once

#include "expr.hpp"

#include <cstddef>
#include <functional>
#include <span>
#include <vector>

namespace mmcal::expression {

// shapeは1次元以上。0次元長を含めば要素数0とし，非空shapeの積だけsize_t overflowを検査する。
[[nodiscard]] std::size_t arrayElementCount(std::span<const std::size_t> shape);

// Arrayの各leafを評価した後に、同一shapeのArrayが返った場合だけ末尾次元へ吸収する。
// scalar/Array混在・異なるchild shapeは元の外側軸を保って一般braceへ戻す。空入力のshapeは維持する。
[[nodiscard]] Expr rebuildEvaluatedArray(
    std::vector<std::size_t> outerShape,
    std::vector<Expr> evaluatedElements);


// packed ArrayのExpr pageだけを評価した結果で再構築する。scalar結果だけなら未変更pageを共有し，
// child Array/Listが返った場合だけ共通のdense/general brace構築規則へ戻す。
[[nodiscard]] Expr rebuildEvaluatedArray(
    const ArrayExpr& source,
    std::span<const std::size_t> replacedIndices,
    std::vector<Expr> evaluatedElements);

// {}の一般構築。矩形かつ同shapeならdense Arrayへ正規化し，そうでなければListとして保持する。
[[nodiscard]] Expr braceValue(std::vector<Expr> elements);

// 最外側のbrace要素を取り出す。dense Arrayの行・blockはstorage共有のsliceとする。
[[nodiscard]] std::vector<Expr> braceChildren(const Expr& expression);

// scalar leafだけを変換し，dense shape・ragged構造・空配列のshapeを保持する。
[[nodiscard]] Expr transformBraceLeaves(
    const Expr& expression, const std::function<Expr(const Expr&)>& transform,
    std::size_t depth = 1);

// 一般brace値の先頭から共通して保証できるdimensionsを返す。
// 例: {{1,2},{3}} -> {2}, {Q(2x3),R(2x2)} -> {2,2}。
[[nodiscard]] std::vector<std::size_t> commonBraceDimensions(const Expr& expression);

// boundedなbrace literalでshapeを再入力可能か。0の後ろに次元が残る場合や巨大な空brace列はreshapeで表示する。
[[nodiscard]] bool braceLiteralPreservesShape(std::span<const std::size_t> shape) noexcept;

} // namespace mmcal::expression
