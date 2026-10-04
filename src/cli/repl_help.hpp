#pragma once

#include <iosfwd>
#include <string_view>

namespace mmcal::evaluation {
class BuiltinRegistry;
}

namespace mmcal::cli {

// 行が:helpコマンドではない場合だけfalseを返す。呼出側はKernelSession::evaluate()より前に処理するため，ヘルプはIn[n]の番号を消費しない。
[[nodiscard]] bool handleReplHelpCommand(
    std::string_view line,
    const evaluation::BuiltinRegistry& registry,
    std::ostream& output);

} // namespace mmcal::cli
