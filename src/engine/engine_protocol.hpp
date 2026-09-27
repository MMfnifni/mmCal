#pragma once

#include <cstddef>
#include <cstdint>
#include <istream>
#include <optional>
#include <ostream>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace mmcal::engine {

inline constexpr std::uint16_t kProtocolMajor = 1;
inline constexpr std::uint16_t kProtocolMinor = 20;
inline constexpr std::uint32_t kMaxFrameBytes = 64u * 1024u * 1024u;

// MCEP (mmCal Engine Protocol) はtransport非依存のlength-framed binary protocol。
// v1ではstdio上で利用するが，wire formatはNamed Pipe等へそのまま移せる。
enum class MessageType : std::uint16_t {
    Hello = 1,
    BuildPlot = 2,
    Cancel = 3,
    Ping = 4,
    Shutdown = 5,
    BuildParametricPlot = 6,
    ExportGraphics = 7,
    NormalizeExpression = 8,
    GeometryMutation = 16,
    GeometryQuery = 17,

    HelloResult = 0x8001,
    PlotResult = 0x8002,
    CancelResult = 0x8003,
    Pong = 0x8004,
    ShutdownAck = 0x8005,
    ExportGraphicsResult = 0x8007,
    NormalizeExpressionResult = 0x8008,
    GeometryMutationResult = 0x8010,
    GeometryQueryResult = 0x8011,
    Error = 0xFFFF
};

enum class ErrorCategory : std::uint16_t {
    Protocol = 1,
    Syntax,
    Domain,
    Type,
    Overflow,
    Name,
    Evaluation,
    Internal,
    ResourceLimit,
    Plot,
    Busy,
    Cancelled,
    Geometry
};

enum class Capability : std::uint64_t {
    PlotCartesian = 1ull << 0,
    Cancellation = 1ull << 1,
    Anchors = 1ull << 2,
    ExactGeometry = 1ull << 3,
    GeometrySession = 1ull << 4,
    UnresolvedOscillation = 1ull << 5,
    GeometryQueries = 1ull << 6,
    PlotParametric = 1ull << 7,
    GraphicsExport = 1ull << 8,
    ExpressionNormalization = 1ull << 9
};

struct Frame final {
    MessageType type = MessageType::Error;
    std::uint16_t flags = 0;
    std::uint64_t requestId = 0;
    std::vector<std::uint8_t> payload;
};

struct ErrorDetails final {
    ErrorCategory category = ErrorCategory::Internal;
    std::string code;
    std::string message;
    std::uint64_t objectId = 0;
    std::optional<std::pair<std::uint32_t, std::uint32_t>> sourceSpan;

    ErrorDetails(
        ErrorCategory errorCategory,
        std::string errorCode,
        std::string errorMessage,
        std::uint64_t relatedObjectId = 0,
        std::optional<std::pair<std::uint32_t, std::uint32_t>> span = std::nullopt)
        : category(errorCategory),
          code(std::move(errorCode)),
          message(std::move(errorMessage)),
          objectId(relatedObjectId),
          sourceSpan(std::move(span)) {}
};

class ProtocolError final : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};

class PayloadReader final {
public:
    explicit PayloadReader(std::span<const std::uint8_t> bytes) noexcept : bytes_(bytes) {}

    [[nodiscard]] std::uint8_t readU8();
    [[nodiscard]] std::uint16_t readU16();
    [[nodiscard]] std::uint32_t readU32();
    [[nodiscard]] std::uint64_t readU64();
    [[nodiscard]] double readF64();
    [[nodiscard]] std::string readString();
    [[nodiscard]] bool empty() const noexcept { return offset_ == bytes_.size(); }
    void requireEnd() const;

private:
    std::span<const std::uint8_t> bytes_;
    std::size_t offset_ = 0;

    [[nodiscard]] std::span<const std::uint8_t> take(std::size_t count);
};

class PayloadWriter final {
public:
    void writeU8(std::uint8_t value);
    void writeU16(std::uint16_t value);
    void writeU32(std::uint32_t value);
    void writeU64(std::uint64_t value);
    void writeF64(double value);
    void writeString(std::string_view value);

    [[nodiscard]] const std::vector<std::uint8_t>& bytes() const noexcept { return bytes_; }
    [[nodiscard]] std::vector<std::uint8_t> takeBytes() && noexcept { return std::move(bytes_); }

private:
    std::vector<std::uint8_t> bytes_;
};

// EOF前にheaderを1 byteも読めなかった場合だけnullopt。途中EOFや不正headerはProtocolError。
[[nodiscard]] std::optional<Frame> readFrame(std::istream& input);
void writeFrame(std::ostream& output, const Frame& frame);
[[nodiscard]] Frame makeErrorFrame(std::uint64_t requestId, const ErrorDetails& error);

} // namespace mmcal::engine
