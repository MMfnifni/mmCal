// 入力テキスト文書
#include "source_document.hpp"

#include <stdexcept>
#include <utility>

namespace mmcal::source {

std::size_t utf8ScalarLength(std::string_view text) noexcept {
    if (text.empty())
        return 0;
    const auto lead = static_cast<unsigned char>(text[0]);
    if (lead < 0x80)
        return 1;
    if (lead < 0xc2 || lead > 0xf4)
        return 0;
    const std::size_t size = lead < 0xe0 ? 2 : lead < 0xf0 ? 3 : 4;
    if (text.size() < size)
        return 0;
    for (std::size_t i = 1; i < size; ++i)
        if ((static_cast<unsigned char>(text[i]) & 0xc0) != 0x80)
            return 0;
    const auto next = static_cast<unsigned char>(text[1]);
    if ((lead == 0xe0 && next < 0xa0) || (lead == 0xed && next >= 0xa0)
        || (lead == 0xf0 && next < 0x90) || (lead == 0xf4 && next >= 0x90))
        return 0;
    return size;
}

SourceDocument::SourceDocument(
    std::size_t inputNumber,
    std::shared_ptr<const std::string> text)
    : inputNumber_(inputNumber), text_(std::move(text)) {
    if (!text_)
        throw std::invalid_argument("Source document text cannot be null");
}

std::size_t SourceDocument::inputNumber() const noexcept {
    return inputNumber_;
}

std::string_view SourceDocument::text() const noexcept {
    return *text_;
}

const std::shared_ptr<const std::string>& SourceDocument::textStorage() const noexcept {
    return text_;
}

} // namespace mmcal::source
