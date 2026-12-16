// 定義・履歴・角度・診断を持つセッション
#include "kernel_session.hpp"

#include "syntax/lexer.hpp"
#include "syntax/parser.hpp"
#include "error/error_message.hpp"
#include "source/source_document.hpp"

#include <memory>
#include <string>
#include <utility>
#include <variant>

namespace mmcal::kernel {
namespace {

[[nodiscard]] syntax::LoweringOptions makeLoweringOptions(
    const symbols::SymbolRegistry& symbols,
    const evaluation::BuiltinRegistry& registry) {
    syntax::LoweringOptions options;
    options.constants = symbols.sourcePredefinedNames();
    options.functions = registry.sourceFunctionNames();
    return options;
}

[[nodiscard]] syntax::ParserOptions makeParserOptions(
    const symbols::SymbolRegistry& symbols,
    const evaluation::BuiltinRegistry& registry,
    const evaluation::UserFunctionRegistry& userFunctions) {
    syntax::ParserOptions options = syntax::ParserOptions::defaults();
    options.constants = symbols.sourcePredefinedNames();
    options.protectedNames = options.constants;
    for (const std::string& name : registry.sourceFunctionNames()) {
        options.protectedNames.insert(name);
        options.functions.insert(name);
    }
    for (const std::string& name : userFunctions.names())
        options.functions.insert(name);
    return options;
}

} // namespace

KernelSession::KernelSession()
    : symbolRegistry_(symbols::SymbolRegistry::defaults(symbolTable_)),
      registry_(evaluation::BuiltinRegistry::defaults(symbolTable_)),
      mathRegistry_(mathematics::MathRegistry::defaults(symbolTable_, registry_)),
      angleSemantics_(mathematics::AngleUnit::Radian),
      lowerer_(makeLoweringOptions(symbolRegistry_, registry_), symbolRegistry_, symbolTable_),
      evaluator_(
          environment_,
          registry_,
          &userFunctions_,
          symbolRegistry_,
          mathRegistry_,
          angleSemantics_) {}

expression::Expr KernelSession::parseExpression(std::string_view sourceText) {
    // Engine等の非REPL consumer向け。履歴・定義・入力番号を変更せず，
    // CLIと同じLexer/Parser/Lowerer設定でExprだけを構築する。
    syntax::ParseBudget parseBudget;
    auto source = std::make_shared<const std::string>(sourceText);
    syntax::Lexer lexer{*source, &parseBudget};
    syntax::Parser parser{
        source,
        lexer.tokenize(),
        makeParserOptions(symbolRegistry_, registry_, userFunctions_),
        &parseBudget};
    return lowerer_.lower(parser.parse());
}

expression::Expr KernelSession::evaluate(std::string_view sourceText) {
    return evaluateImpl(sourceText, nullptr);
}

expression::Expr KernelSession::evaluate(
    std::string_view sourceText,
    const evaluation::EvaluationCancellationToken& cancellation) {
    return evaluateImpl(sourceText, &cancellation);
}

expression::Expr KernelSession::preparePlotExpression(
    std::string_view sourceText,
    const expression::Symbol& variable,
    const evaluation::EvaluationCancellationToken* cancellation) {
    evaluation::EvaluationBudget budget{evaluator_.evaluationLimits(), cancellation};
    auto* active = evaluation::currentEvaluationBudget();
    evaluation::EvaluationBudgetScope scope{active ? active : &budget};
    (active ? active : &budget)->checkInputBytes(sourceText.size());
    return evaluator_.preparePlotExpression(parseExpression(sourceText), variable);
}

expression::Expr KernelSession::evaluatePlotPoint(
    const expression::Expr& expression,
    const expression::Symbol& variable,
    const expression::Expr& coordinate,
    const evaluation::EvaluationCancellationToken* cancellation) {
    evaluation::EvaluationBudget budget{evaluator_.evaluationLimits(), cancellation};
    auto* active = evaluation::currentEvaluationBudget();
    evaluation::EvaluationBudgetScope scope{active ? active : &budget};
    // 数値を式木へ一律代入せず，通常評価器の局所束縛で自由変数だけを評価する。
    environment_.pushScope();
    try {
        environment_.setLocal(variable, coordinate);
        auto result = evaluator_.evaluate(expression);
        environment_.popScope();
        return result;
    }
    catch (...) {
        environment_.popScope();
        throw;
    }
}

expression::Expr KernelSession::evaluateImpl(
    std::string_view sourceText,
    const evaluation::EvaluationCancellationToken* cancellation) {
    exitRequested_ = false;
    clearRequested_ = false;
    definitionsChanged_ = false;
    diagnostics_.clear();
    evaluation::EvaluationBudget evaluationBudget{
        evaluator_.evaluationLimits(), cancellation};
    lastEvaluationUsage_ = {};
    try {
        evaluationBudget.checkInputBytes(sourceText.size());
    }
    catch (...) {
        lastEvaluationUsage_ = evaluationBudget.usage();
        throw;
    }

    // Frontendで式として成立しなかった入力は履歴番号を消費しない。
    // エラー表示には次の入力番号を使い，正常にloweringできた時点で確定する。
    const std::size_t pendingInputNumber = nextInputNumber();
    auto source = std::make_shared<const std::string>(sourceText);
    auto document = std::make_shared<const source::SourceDocument>(pendingInputNumber, source);

    try {
        // LexerとParserで同じbudgetを共有し，危険な入力をAST/Lowererの手前で止める。
        syntax::ParseBudget parseBudget;
        syntax::Lexer lexer{*source, &parseBudget};
        syntax::Parser parser{
            source,
            lexer.tokenize(),
            makeParserOptions(symbolRegistry_, registry_, userFunctions_),
            &parseBudget};
        syntax::SyntaxTree tree = parser.parse();
        syntax::LoweringResult lowered = lowerer_.lowerTracked(tree, document);

        inputCount_ = pendingInputNumber;
        // clearHistory後も画面の絶対入力番号とvector indexを一致させるため、
        // emplaceではなく現在の入力番号までslotを確保する。
        inputHistory_.resize(inputCount_);
        outputHistory_.resize(inputCount_);
        inputHistory_.back() = lowered.expression;
        outputHistory_.back().reset();

        const evaluation::EvaluationContext context{
            history_, inputHistory_, outputHistory_, &diagnostics_,
            &exitRequested_, &clearRequested_, &definitionsChanged_, &angleSemantics_,
            &evaluationBudget};
        expression::Expr result = evaluator_.evaluate(
            lowered.expression,
            lowered.origins,
            context);
        lastEvaluationUsage_ = evaluationBudget.usage();

        // Clear[]は現在の入力を履歴へ残さず、履歴番号も1へ戻す。
        // 定義と履歴だけを消し、角度設定やRNG stateは保持する。
        if (clearRequested_) {
            clearDefinitions();
            history_.clear();
            inputHistory_.clear();
            outputHistory_.clear();
            diagnostics_.clear();
            inputCount_ = 0;
            return result;
        }

        if (definitionsChanged_)
            resetKnownNames();
        else
            rememberSuccessfulDefinition(tree);

        history_.push_back(result);
        outputHistory_.back() = result;
        return result;
    }
    catch (error::CalcError& exception) {
        lastEvaluationUsage_ = evaluationBudget.usage();
        // Lexer/Parser段階のエラーにも入力文書を結び付け、表示側を一貫させる。
        if (exception.span())
            exception.attachDocumentIfMissing(document);
        throw;
    }
    catch (...) {
        lastEvaluationUsage_ = evaluationBudget.usage();
        throw;
    }
}

const expression::Expr* KernelSession::history(std::size_t depth) const noexcept {
    if (depth == 0 || depth > history_.size())
        return nullptr;

    return &history_[history_.size() - depth];
}

const expression::Expr* KernelSession::inputHistory(std::size_t index) const noexcept {
    if (index == 0 || index > inputHistory_.size() || !inputHistory_[index - 1])
        return nullptr;
    return &*inputHistory_[index - 1];
}

const expression::Expr* KernelSession::outputHistory(std::size_t index) const noexcept {
    if (index == 0 || index > outputHistory_.size() || !outputHistory_[index - 1])
        return nullptr;
    return &*outputHistory_[index - 1];
}

std::span<const evaluation::EvaluationDiagnostic> KernelSession::diagnostics() const noexcept {
    return diagnostics_;
}

std::size_t KernelSession::historySize() const noexcept {
    return history_.size();
}

std::size_t KernelSession::inputCount() const noexcept {
    return inputCount_;
}

std::size_t KernelSession::nextInputNumber() const noexcept {
    return inputCount_ + 1;
}

bool KernelSession::exitRequested() const noexcept {
    return exitRequested_;
}

bool KernelSession::clearRequested() const noexcept {
    return clearRequested_;
}

void KernelSession::clearHistory() noexcept {
    history_.clear();
    inputHistory_.clear();
    outputHistory_.clear();
    diagnostics_.clear();
}

void KernelSession::clearDefinitions() {
    environment_.clear();
    userFunctions_.clear();
    resetKnownNames();
}

void KernelSession::resetForIndependentEvaluation() {
    clearDefinitions();
    clearHistory();
    inputCount_ = 0;
    exitRequested_ = false;
    clearRequested_ = false;
    definitionsChanged_ = false;
    lastEvaluationUsage_ = {};
}

void KernelSession::reset() {
    resetForIndependentEvaluation();
    evaluator_.reseedRandomFromEntropy();
}

const evaluation::Environment& KernelSession::environment() const noexcept {
    return environment_;
}

const evaluation::BuiltinRegistry& KernelSession::builtinRegistry() const noexcept {
    return registry_;
}

const symbols::SymbolTable& KernelSession::symbolTable() const noexcept {
    return symbolTable_;
}

const symbols::SymbolRegistry& KernelSession::symbolRegistry() const noexcept {
    return symbolRegistry_;
}

const mathematics::MathRegistry& KernelSession::mathRegistry() const noexcept {
    return mathRegistry_;
}

mathematics::AngleUnit KernelSession::defaultAngleUnit() const noexcept {
    return angleSemantics_.defaultUnit();
}

const mathematics::AngleSemantics& KernelSession::angleSemantics() const noexcept {
    return angleSemantics_;
}

void KernelSession::setDefaultAngleUnit(mathematics::AngleUnit unit) noexcept {
    angleSemantics_.setDefaultUnit(unit);
}

const evaluation::UserFunctionRegistry& KernelSession::userFunctions() const noexcept {
    return userFunctions_;
}

void KernelSession::setEvaluationDepthLimit(std::size_t limit) {
    evaluator_.setDepthLimit(limit);
}

std::size_t KernelSession::evaluationDepthLimit() const noexcept {
    return evaluator_.depthLimit();
}

void KernelSession::setEvaluationLimits(evaluation::EvaluationLimits limits) {
    evaluator_.setEvaluationLimits(std::move(limits));
}

const evaluation::EvaluationLimits& KernelSession::evaluationLimits() const noexcept {
    return evaluator_.evaluationLimits();
}

const evaluation::EvaluationUsage& KernelSession::lastEvaluationUsage() const noexcept {
    return lastEvaluationUsage_;
}

void KernelSession::rememberSuccessfulDefinition(const syntax::SyntaxTree& tree) {
    const auto* assignment = std::get_if<syntax::AssignmentSyntax>(&tree.root().data);
    if (!assignment)
        return;

    if (const auto* identifier = std::get_if<syntax::IdentifierSyntax>(
        &assignment->target->data)) {
        lowerer_.options().variables.insert(identifier->name);
        return;
    }

    if (const auto* signature = std::get_if<syntax::FunctionSignatureSyntax>(
        &assignment->target->data))
        lowerer_.options().functions.insert(signature->name);
}

void KernelSession::resetKnownNames() {
    lowerer_.options().variables.clear();
    for (const auto& [symbol, value] : environment_.definitions()) {
        static_cast<void>(value);
        lowerer_.options().variables.insert(symbol.name());
    }

    lowerer_.options().functions = registry_.sourceFunctionNames();
    if (userFunctions_.size() != 0)
        for (const std::string& name : userFunctions_.names())
            lowerer_.options().functions.insert(name);
}

} // namespace mmcal::kernel
