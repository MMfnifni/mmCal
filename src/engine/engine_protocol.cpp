#include "engine_protocol.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstring>
#include <limits>

namespace mmcal::engine {
namespace {

constexpr std::array<std::uint8_t, 4> kMagic{'M', 'C', 'E', 'P'};
constexpr std::size_t kHeaderBytes = 24;

[[nodiscard]] std::uint16_t decodeU16(const std::uint8_t* data) noexcept {
    return static_cast<std::uint16_t>(data[0])
        | static_cast<std::uint16_t>(data[1]) << 8;
}

[[nodiscard]] std::uint32_t decodeU32(const std::uint8_t* data) noexcept {
    std::uint32_t value = 0;
    for (unsigned i = 0; i < 4; ++i)
        value |= static_cast<std::uint32_t>(data[i]) << (8u * i);
    return value;
}

[[nodiscard]] std::uint64_t decodeU64(const std::uint8_t* data) noexcept {
    std::uint64_t value = 0;
    for (unsigned i = 0; i < 8; ++i)
        value |= static_cast<std::uint64_t>(data[i]) << (8u * i);
    return value;
}

void encodeU16(std::uint8_t* data, std::uint16_t value) noexcept {
    for (unsigned i = 0; i < 2; ++i)
        data[i] = static_cast<std::uint8_t>(value >> (8u * i));
}

void encodeU32(std::uint8_t* data, std::uint32_t value) noexcept {
    for (unsigned i = 0; i < 4; ++i)
        data[i] = static_cast<std::uint8_t>(value >> (8u * i));
}

void encodeU64(std::uint8_t* data, std::uint64_t value) noexcept {
    for (unsigned i = 0; i < 8; ++i)
        data[i] = static_cast<std::uint8_t>(value >> (8u * i));
}

void appendInteger(std::vector<std::uint8_t>& bytes, std::uint64_t value, unsigned width) {
    for (unsigned i = 0; i < width; ++i)
        bytes.push_back(static_cast<std::uint8_t>(value >> (8u * i)));
}

} // namespace

std::span<const std::uint8_t> PayloadReader::take(std::size_t count) {
    if (count > bytes_.size() - offset_)
        throw ProtocolError{"Truncated MCEP payload"};
    const auto result = bytes_.subspan(offset_, count);
    offset_ += count;
    return result;
}

std::uint8_t PayloadReader::readU8() {
    return take(1)[0];
}

std::uint16_t PayloadReader::readU16() {
    const auto bytes = take(2);
    return decodeU16(bytes.data());
}

std::uint32_t PayloadReader::readU32() {
    const auto bytes = take(4);
    return decodeU32(bytes.data());
}

std::uint64_t PayloadReader::readU64() {
    const auto bytes = take(8);
    return decodeU64(bytes.data());
}

double PayloadReader::readF64() {
    const std::uint64_t bits = readU64();
    return std::bit_cast<double>(bits);
}

std::string PayloadReader::readString() {
    const std::uint32_t length = readU32();
    const auto bytes = take(length);
    return std::string{reinterpret_cast<const char*>(bytes.data()), bytes.size()};
}

void PayloadReader::requireEnd() const {
    if (!empty())
        throw ProtocolError{"Unexpected trailing bytes in MCEP payload"};
}

void PayloadWriter::writeU8(std::uint8_t value) {
    bytes_.push_back(value);
}

void PayloadWriter::writeU16(std::uint16_t value) {
    appendInteger(bytes_, value, 2);
}

void PayloadWriter::writeU32(std::uint32_t value) {
    appendInteger(bytes_, value, 4);
}

void PayloadWriter::writeU64(std::uint64_t value) {
    appendInteger(bytes_, value, 8);
}

void PayloadWriter::writeF64(double value) {
    writeU64(std::bit_cast<std::uint64_t>(value));
}

void PayloadWriter::writeString(std::string_view value) {
    if (value.size() > std::numeric_limits<std::uint32_t>::max())
        throw ProtocolError{"MCEP string is too large"};
    writeU32(static_cast<std::uint32_t>(value.size()));
    bytes_.insert(bytes_.end(), value.begin(), value.end());
}

std::optional<Frame> readFrame(std::istream& input) {
    std::array<std::uint8_t, kHeaderBytes> header{};
    input.read(reinterpret_cast<char*>(header.data()), static_cast<std::streamsize>(header.size()));
    const std::streamsize headerRead = input.gcount();
    if (headerRead == 0 && input.eof())
        return std::nullopt;
    if (headerRead != static_cast<std::streamsize>(header.size()))
        throw ProtocolError{"Truncated MCEP frame header"};
    if (!std::equal(kMagic.begin(), kMagic.end(), header.begin()))
        throw ProtocolError{"Invalid MCEP frame magic"};

    const std::uint16_t major = decodeU16(header.data() + 4);
    const std::uint16_t minor = decodeU16(header.data() + 6);
    if (major != kProtocolMajor)
        throw ProtocolError{"Unsupported MCEP major version"};
    if (minor > kProtocolMinor)
        throw ProtocolError{"Unsupported MCEP minor version"};

    Frame frame;
    frame.type = static_cast<MessageType>(decodeU16(header.data() + 8));
    frame.flags = decodeU16(header.data() + 10);
    frame.requestId = decodeU64(header.data() + 12);
    const std::uint32_t payloadBytes = decodeU32(header.data() + 20);
    if (payloadBytes > kMaxFrameBytes)
        throw ProtocolError{"MCEP frame exceeds maximum payload size"};

    frame.payload.resize(payloadBytes);
    if (payloadBytes != 0) {
        input.read(
            reinterpret_cast<char*>(frame.payload.data()),
            static_cast<std::streamsize>(payloadBytes));
        if (input.gcount() != static_cast<std::streamsize>(payloadBytes))
            throw ProtocolError{"Truncated MCEP frame payload"};
    }
    return frame;
}

void writeFrame(std::ostream& output, const Frame& frame) {
    if (frame.payload.size() > kMaxFrameBytes)
        throw ProtocolError{"MCEP frame exceeds maximum payload size"};

    std::array<std::uint8_t, kHeaderBytes> header{};
    std::copy(kMagic.begin(), kMagic.end(), header.begin());
    encodeU16(header.data() + 4, kProtocolMajor);
    encodeU16(header.data() + 6, kProtocolMinor);
    encodeU16(header.data() + 8, static_cast<std::uint16_t>(frame.type));
    encodeU16(header.data() + 10, frame.flags);
    encodeU64(header.data() + 12, frame.requestId);
    encodeU32(header.data() + 20, static_cast<std::uint32_t>(frame.payload.size()));

    output.write(reinterpret_cast<const char*>(header.data()), static_cast<std::streamsize>(header.size()));
    if (!frame.payload.empty())
        output.write(
            reinterpret_cast<const char*>(frame.payload.data()),
            static_cast<std::streamsize>(frame.payload.size()));
    output.flush();
    if (!output)
        throw ProtocolError{"Failed to write MCEP frame"};
}

Frame makeErrorFrame(std::uint64_t requestId, const ErrorDetails& error) {
    PayloadWriter payload;
    payload.writeU16(static_cast<std::uint16_t>(error.category));
    payload.writeString(error.code);
    payload.writeString(error.message);
    payload.writeU64(error.objectId);
    payload.writeU8(error.sourceSpan.has_value() ? 1u : 0u);
    if (error.sourceSpan) {
        payload.writeU32(error.sourceSpan->first);
        payload.writeU32(error.sourceSpan->second);
    }
    return Frame{MessageType::Error, 0, requestId, std::move(payload).takeBytes()};
}

} // namespace mmcal::engine
