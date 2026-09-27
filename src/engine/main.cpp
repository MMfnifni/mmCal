#include "engine_protocol.hpp"
#include "geometry_service.hpp"
#include "export_service.hpp"
#include "plot_service.hpp"

#include "error/error_message.hpp"
#include "formatting/expr_formatter.hpp"
#include "kernel/kernel_session.hpp"

#include "../../version.h"

#include <atomic>
#include <cstdint>
#include <iostream>
#include <mutex>
#include <span>
#include <string_view>
#include <thread>
#include <vector>

#ifdef _WIN32
#include <fcntl.h>
#include <io.h>
#endif

namespace {

using mmcal::engine::ErrorCategory;
using mmcal::engine::ErrorDetails;
using mmcal::engine::Frame;
using mmcal::engine::MessageType;
using mmcal::engine::PayloadReader;
using mmcal::engine::PayloadWriter;

void setBinaryStandardStreams() {
#ifdef _WIN32
    _setmode(_fileno(stdin), _O_BINARY);
    _setmode(_fileno(stdout), _O_BINARY);
#endif
}

[[nodiscard]] Frame helloResult(std::uint64_t requestId) {
    PayloadWriter payload;
    payload.writeString(MMCAL_VERSION_STRING);
    payload.writeU16(mmcal::engine::kProtocolMajor);
    payload.writeU16(mmcal::engine::kProtocolMinor);
    constexpr std::uint64_t capabilities =
        static_cast<std::uint64_t>(mmcal::engine::Capability::PlotCartesian)
        | static_cast<std::uint64_t>(mmcal::engine::Capability::Cancellation)
        | static_cast<std::uint64_t>(mmcal::engine::Capability::Anchors)
        | static_cast<std::uint64_t>(mmcal::engine::Capability::ExactGeometry)
        | static_cast<std::uint64_t>(mmcal::engine::Capability::GeometrySession)
        | static_cast<std::uint64_t>(mmcal::engine::Capability::UnresolvedOscillation)
        | static_cast<std::uint64_t>(mmcal::engine::Capability::GeometryQueries)
        | static_cast<std::uint64_t>(mmcal::engine::Capability::PlotParametric)
        | static_cast<std::uint64_t>(mmcal::engine::Capability::GraphicsExport)
        | static_cast<std::uint64_t>(mmcal::engine::Capability::ExpressionNormalization);
    payload.writeU64(capabilities);
    payload.writeU32(mmcal::engine::kMaxFrameBytes);
    return Frame{MessageType::HelloResult, 0, requestId, std::move(payload).takeBytes()};
}

} // namespace

int main(int argc, char** argv) {
    if (argc == 2 && std::string_view{argv[1]} == "--version") {
        std::cout << "mmCal.Engine " << MMCAL_VERSION_STRING << '\n';
        return 0;
    }
    if (argc != 2 || std::string_view{argv[1]} != "--stdio") {
        std::cerr << "Usage: mmCal.Engine --stdio\n";
        return 2;
    }

    setBinaryStandardStreams();

    mmcal::engine::PlotService plotService;
    mmcal::engine::GeometryService geometryService;
    mmcal::engine::ExportService exportService{geometryService};
    mmcal::kernel::KernelSession expressionKernel;
    mmcal::evaluation::EvaluationCancellationToken cancellation;
    std::mutex outputMutex;
    std::atomic<bool> busy{false};
    std::atomic<std::uint64_t> activeRequestId{0};
    std::thread worker;

    const auto send = [&](const Frame& frame) {
        std::scoped_lock lock{outputMutex};
        mmcal::engine::writeFrame(std::cout, frame);
    };

    bool shutdownRequested = false;
    try {
        while (!shutdownRequested) {
            auto frame = mmcal::engine::readFrame(std::cin);
            if (!frame)
                break;

            switch (frame->type) {
            case MessageType::Hello: {
                PayloadReader reader{frame->payload};
                reader.requireEnd();
                send(helloResult(frame->requestId));
                break;
            }

            case MessageType::BuildPlot:
            case MessageType::BuildParametricPlot:
            case MessageType::ExportGraphics: {
                if (busy.load(std::memory_order_acquire)) {
                    send(mmcal::engine::makeErrorFrame(frame->requestId, ErrorDetails{
                        ErrorCategory::Busy,
                        "Busy",
                        "mmCal.Engine already has an active calculation"}));
                    break;
                }
                if (worker.joinable())
                    worker.join();

                cancellation.reset();
                activeRequestId.store(frame->requestId, std::memory_order_release);
                busy.store(true, std::memory_order_release);
                const std::uint64_t requestId = frame->requestId;
                const MessageType requestType = frame->type;
                std::vector<std::uint8_t> payload = std::move(frame->payload);
                worker = std::thread([&, requestId, requestType, payload = std::move(payload)]() mutable {
                    Frame response;
                    if (requestType == MessageType::BuildParametricPlot)
                        response = plotService.buildParametricPlot(requestId, payload, cancellation);
                    else if (requestType == MessageType::ExportGraphics)
                        response = exportService.exportGraphics(requestId, payload, cancellation);
                    else
                        response = plotService.buildPlot(requestId, payload, cancellation);
                    activeRequestId.store(0, std::memory_order_release);
                    busy.store(false, std::memory_order_release);
                    try {
                        send(response);
                    }
                    catch (const std::exception& exception) {
                        std::cerr << "mmCal.Engine output failure: " << exception.what() << '\n';
                    }
                });
                break;
            }

            case MessageType::NormalizeExpression: {
                if (busy.load(std::memory_order_acquire)) {
                    send(mmcal::engine::makeErrorFrame(frame->requestId, ErrorDetails{
                        ErrorCategory::Busy,
                        "Busy",
                        "Expression normalization is unavailable during an active calculation"}));
                    break;
                }
                if (worker.joinable())
                    worker.join();

                try {
                    PayloadReader reader{frame->payload};
                    const std::string source = reader.readString();
                    reader.requireEnd();
                    if (source.empty())
                        throw mmcal::engine::ProtocolError{"Expression normalization requires a source expression"};

                    // mmPlotが構築したexact式を，documentへ保存する直前に一度だけ
                    // mmCalの通常評価器へ通す。GUI側で独自の代数簡約を持たない。
                    const auto normalized = expressionKernel.evaluate(source);
                    PayloadWriter payload;
                    payload.writeString(mmcal::formatting::formatExpr(normalized));
                    send(Frame{
                        MessageType::NormalizeExpressionResult,
                        0,
                        frame->requestId,
                        std::move(payload).takeBytes()});
                }
                catch (const mmcal::engine::ProtocolError& exception) {
                    send(mmcal::engine::makeErrorFrame(frame->requestId, ErrorDetails{
                        ErrorCategory::Protocol,
                        "InvalidNormalizeExpression",
                        exception.what()}));
                }
                catch (const mmcal::error::CalcError& exception) {
                    send(mmcal::engine::makeErrorFrame(frame->requestId, ErrorDetails{
                        ErrorCategory::Evaluation,
                        "NormalizeExpressionFailed",
                        exception.what()}));
                }
                catch (const std::exception& exception) {
                    send(mmcal::engine::makeErrorFrame(frame->requestId, ErrorDetails{
                        ErrorCategory::Internal,
                        "NormalizeExpressionFailed",
                        exception.what()}));
                }
                break;
            }

            case MessageType::Cancel: {
                try {
                    PayloadReader reader{frame->payload};
                    const std::uint64_t targetRequestId = reader.readU64();
                    reader.requireEnd();
                    const bool accepted = busy.load(std::memory_order_acquire)
                        && activeRequestId.load(std::memory_order_acquire) == targetRequestId;
                    if (accepted)
                        cancellation.requestCancellation();

                    PayloadWriter payload;
                    payload.writeU64(targetRequestId);
                    payload.writeU8(accepted ? 1u : 0u);
                    send(Frame{
                        MessageType::CancelResult,
                        0,
                        frame->requestId,
                        std::move(payload).takeBytes()});
                }
                catch (const mmcal::engine::ProtocolError& exception) {
                    send(mmcal::engine::makeErrorFrame(frame->requestId, ErrorDetails{
                        ErrorCategory::Protocol,
                        "InvalidCancel",
                        exception.what()}));
                }
                break;
            }

            case MessageType::GeometryMutation: {
                if (busy.load(std::memory_order_acquire)) {
                    send(mmcal::engine::makeErrorFrame(frame->requestId, ErrorDetails{
                        ErrorCategory::Busy,
                        "Busy",
                        "Geometry mutation is unavailable during an active calculation"}));
                    break;
                }
                if (worker.joinable())
                    worker.join();
                send(geometryService.mutate(frame->requestId, frame->payload));
                break;
            }

            case MessageType::GeometryQuery: {
                if (busy.load(std::memory_order_acquire)) {
                    send(mmcal::engine::makeErrorFrame(frame->requestId, ErrorDetails{
                        ErrorCategory::Busy,
                        "Busy",
                        "Geometry query is unavailable during an active calculation"}));
                    break;
                }
                if (worker.joinable())
                    worker.join();

                cancellation.reset();
                activeRequestId.store(frame->requestId, std::memory_order_release);
                busy.store(true, std::memory_order_release);
                const std::uint64_t requestId = frame->requestId;
                std::vector<std::uint8_t> payload = std::move(frame->payload);
                worker = std::thread([&, requestId, payload = std::move(payload)]() mutable {
                    Frame response = geometryService.query(requestId, payload, cancellation);
                    activeRequestId.store(0, std::memory_order_release);
                    busy.store(false, std::memory_order_release);
                    try {
                        send(response);
                    }
                    catch (const std::exception& exception) {
                        std::cerr << "mmCal.Engine output failure: " << exception.what() << '\n';
                    }
                });
                break;
            }

            case MessageType::Ping: {
                PayloadReader reader{frame->payload};
                reader.requireEnd();
                send(Frame{MessageType::Pong, 0, frame->requestId, {}});
                break;
            }

            case MessageType::Shutdown: {
                PayloadReader reader{frame->payload};
                reader.requireEnd();
                if (busy.load(std::memory_order_acquire))
                    cancellation.requestCancellation();
                send(Frame{MessageType::ShutdownAck, 0, frame->requestId, {}});
                shutdownRequested = true;
                break;
            }

            default:
                send(mmcal::engine::makeErrorFrame(frame->requestId, ErrorDetails{
                    ErrorCategory::Protocol,
                    "UnknownMessageType",
                    "Unsupported MCEP message type"}));
                break;
            }
        }
    }
    catch (const mmcal::engine::ProtocolError& exception) {
        try {
            send(mmcal::engine::makeErrorFrame(0, ErrorDetails{
                ErrorCategory::Protocol,
                "ProtocolError",
                exception.what()}));
        }
        catch (...) {
        }
        std::cerr << "mmCal.Engine protocol error: " << exception.what() << '\n';
    }
    catch (const std::exception& exception) {
        std::cerr << "mmCal.Engine fatal error: " << exception.what() << '\n';
    }

    if (busy.load(std::memory_order_acquire))
        cancellation.requestCancellation();
    if (worker.joinable())
        worker.join();
    return 0;
}
