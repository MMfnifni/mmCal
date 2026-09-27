#pragma once

#include "evaluation/evaluation_budget.hpp"
#include "mathematics/angle.hpp"
#include "plot/plot_program.hpp"

#include <array>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <variant>
#include <vector>

namespace mmcal::engine {

struct NumericCirclePointConstraint final {
    double x = 0.0;
    double y = 0.0;
};

struct NumericCircleLineConstraint final {
    // a*x+b*y+c=0。a,bはsolver構築時に単位長へ正規化する。
    double a = 0.0;
    double b = 0.0;
    double c = 0.0;
    // 同一supportを複数slotへ指定した場合に，独立した接点かどうかを検証する識別子。
    std::size_t supportIdentity = 0;
};

struct NumericCircleCircleConstraint final {
    double x = 0.0;
    double y = 0.0;
    double radius = 0.0;
    // 同一supportを複数slotへ指定した場合に，独立した接点かどうかを検証する識別子。
    std::size_t supportIdentity = 0;
};

struct NumericCircleRadiusConstraint final {
    double radius = 0.0;
};

struct NumericCircleFormulaConstraint final {
    plot::PlotProgram program;
    mathematics::AngleSemantics angles = mathematics::defaultAngleSemantics();
    // 0はidentity不明。同一の非zero identityを持つFormula拘束は同じsupportを
    // 別々の接点で満たす必要がある。GUIで同じFunctionをTT/TTTへ使うための情報。
    std::size_t supportIdentity = 0;
};

using NumericCircleConstraint = std::variant<
    NumericCirclePointConstraint,
    NumericCircleLineConstraint,
    NumericCircleCircleConstraint,
    NumericCircleRadiusConstraint,
    NumericCircleFormulaConstraint>;

struct CircleConstraintSearchBounds final {
    double xMinimum = -10.0;
    double xMaximum = 10.0;
    double yMinimum = -10.0;
    double yMaximum = 10.0;
};

// Branchを単なるbit maskで捨てず，候補がどの接触族から来たかを保持する。
// Circleの二つの代数branchのうちinternal側は，半径比較によってさらに
// Encloses/EnclosedByへ分類する。
enum class NumericCircleContactFamily : std::uint8_t {
    None,
    Point,
    LinePositiveSide,
    LineNegativeSide,
    CircleExternal,
    CircleEnclosesSupport,
    CircleEnclosedBySupport,
    FixedRadius,
    FormulaPositiveNormal,
    FormulaNegativeNormal
};

struct NumericCircleContact final {
    NumericCircleContactFamily family = NumericCircleContactFamily::None;
    double x = std::numeric_limits<double>::quiet_NaN();
    double y = std::numeric_limits<double>::quiet_NaN();
    double formulaParameter = std::numeric_limits<double>::quiet_NaN();
};

struct NumericCircleCandidate final {
    double centerX = 0.0;
    double centerY = 0.0;
    double radius = 0.0;
    double maximumResidual = 0.0;
    double uncertainty = 0.0;
    std::array<NumericCircleContact, 3> contacts{};
};

enum class NumericCircleSolveStatus {
    Success,
    Cancelled,
    InvalidInput
};

enum class NumericCircleSolutionSetKind {
    Unknown,
    Empty,
    Finite,
    Infinite
};

struct NumericCircleSolveResult final {
    NumericCircleSolveStatus status = NumericCircleSolveStatus::InvalidInput;
    std::vector<NumericCircleCandidate> candidates;
    // trueは，有限個の接触familyをすべて処理して解なしを含めて列挙完了したことを表す。
    // 任意Formulaのsampling探索は，budgetを使い切らなくてもfalseである。
    bool complete = false;
    bool searchBudgetExhausted = false;
    bool degenerateFamilies = false;
    std::size_t exploredFamilies = 0;
    NumericCircleSolutionSetKind solutionSet = NumericCircleSolutionSetKind::Unknown;
};

struct NumericCircleSolveOptions final {
    const evaluation::EvaluationCancellationToken* cancellation = nullptr;
    std::chrono::milliseconds timeBudget{3000};
    std::size_t seedsPerBranch = 72;
    std::size_t maximumIterations = 48;
    std::size_t oneFormulaSamples = 513;
};

// Formulaなしは，接触familyごとの線形化と一つの二次式によって全候補を列挙する。
// Formula一本は接点parameter一変数へ縮退し，Formula二本以上だけを公平な多始点
// local searchへ送る。返却候補は常に元の全拘束へ再代入して検証する。
[[nodiscard]] NumericCircleSolveResult solveNumericCircleConstraints(
    const std::vector<NumericCircleConstraint>& constraints,
    const CircleConstraintSearchBounds& bounds,
    const NumericCircleSolveOptions& options = {});

} // namespace mmcal::engine
