"""mmCal.Engine の標準入出力通信と，同一プロセス内の状態・中断・出力を検査する。"""

import argparse
from pathlib import Path
import struct
import subprocess
import tempfile
import threading
import xml.etree.ElementTree as ET


HEADER = struct.Struct("<4sHHHHQI")
HELLO, PLOT, CANCEL, PING, SHUTDOWN, PARAMETRIC, EXPORT, NORMALIZE = range(1, 9)
MUTATE = 16
ERROR = 0xFFFF
VIEW = struct.pack("<6dHB", -2, 2, -2, 2, 100, 100, 100, 0)


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def string(value):
    data = value.encode("utf-8")
    return struct.pack("<I", len(data)) + data


def frame(kind, request_id, payload=b""):
    return HEADER.pack(b"MCEP", 1, 20, kind, 0, request_id, len(payload)) + payload


def receive(process):
    header = process.stdout.read(HEADER.size)
    require(len(header) == HEADER.size, "Unexpected EOF while waiting for an MCEP response")
    magic, major, minor, kind, flags, request_id, size = HEADER.unpack(header)
    require((magic, major, flags) == (b"MCEP", 1, 0) and minor >= 20, "Invalid MCEP header")
    require(size <= 64 * 1024 * 1024, "Excessive response size")
    payload = process.stdout.read(size)
    require(len(payload) == size, "Truncated response payload")
    return request_id, kind, payload


def export_request(filename, expression):
    # SVG・座標系・ラスタ設定の後に，函数と保存済みの点を1件ずつ渡す。
    options = struct.pack("<BBdBBBI", 0, 0, 96, 2, 0, 0, 2)
    curve = struct.pack("<BQI", 0, 1, 0xFFFF0000) + string(expression) + string("x")
    point = struct.pack("<BQI", 2, 3, 0xFF0000FF)
    return string(filename) + b"\0" + VIEW + options + curve + point


def run_workflows(process, directory):
    def request(kind, request_id, data=b"", expected=None):
        process.stdin.write(frame(kind, request_id, data))
        process.stdin.flush()
        reply_id, reply_kind, reply = receive(process)
        expected = kind | 0x8000 if expected is None else expected
        require((reply_id, reply_kind) == (request_id, expected),
                f"Request {request_id} received {reply_id}/{reply_kind:#x}: {reply[:120]!r}")
        return reply

    hello = request(HELLO, 1)
    version_size, = struct.unpack_from("<I", hello)
    major, minor, capabilities, limit = struct.unpack("<HHQI", hello[4 + version_size:])
    require(version_size and major == 1 and minor >= 20 and limit == 64 * 1024 * 1024,
            "Invalid protocol negotiation")
    require(capabilities & 0x393 == 0x393, "Missing plot, cancellation, geometry, export or normalization")
    require(request(PING, 2) == b"", "Pong must have no payload")
    require(request(NORMALIZE, 3, string("a:=41")) == string("41"), "Assignment failed")
    error = request(NORMALIZE, 4, string("1+"), ERROR)
    require(error.startswith(struct.pack("<H", 7) + string("NormalizeExpressionFailed")),
            "Invalid expression did not produce an evaluation diagnostic")
    require(request(NORMALIZE, 5, string("a+%")) == string("82"), "Error changed state or history")
    require(request(CANCEL, 6, struct.pack("<Q", 5)) == struct.pack("<QB", 5, 0),
            "An already completed request was cancelled")

    # ワーカーの応答と制御要求の応答は前後するため，要求番号で照合する。
    process.stdin.write(frame(NORMALIZE, 7, string("inverse[identity[500]]"))
                        + frame(CANCEL, 8, struct.pack("<Q", 7)))
    process.stdin.flush()
    replies = {key: (kind, data) for key, kind, data in (receive(process), receive(process))}
    require(replies.get(8) == (0x8003, struct.pack("<QB", 7, 1)), "Cancel was not acknowledged")
    require(7 in replies and replies[7][0] == ERROR and
            replies[7][1].startswith(struct.pack("<H", 12) + string("Cancelled")),
            "Interrupted request did not report cancellation")
    require(request(NORMALIZE, 9, string("a+%")) == string("123"), "Cancel changed state or history")

    for kind, fields in ((PLOT, ("x", "x")), (PARAMETRIC, ("t", "t^2", "t", "-1", "1"))):
        data = struct.pack("<Q", 15) + b"".join(map(string, fields)) + VIEW
        plot = request(kind, 10 if kind == PLOT else 11, data, 0x8002)
        object_id, curves, segments = struct.unpack_from("<Q48xI8xI", plot)
        require(object_id == 15 and curves == 1 and segments > 0, "Empty or unrelated plot")

    point = struct.pack("<BQ", 1, 3) + string("0") + string("0")
    mutation = request(MUTATE, 12, point)
    require(mutation.startswith(struct.pack("<BII", 1, 0, 1)), "Point not saved")
    path = directory / "result.svg"
    path.write_bytes(b"ORIGINAL")
    error = request(EXPORT, 13, export_request(path.name, "1+"), ERROR)
    require(error.startswith(struct.pack("<H", 2) + string("SyntaxError")), "Wrong export diagnostic")
    require(path.read_bytes() == b"ORIGINAL", "Failed export replaced the original")
    result = request(EXPORT, 14, export_request(path.name, "x"))
    require(result == string(path.name) + struct.pack("<Q", path.stat().st_size), "Incorrect export result")
    svg = ET.parse(path)
    require(svg.find(".//{*}path") is not None and svg.find(".//{*}circle") is not None,
            "SVG lost the curve or the saved point")
    blocked = directory / "blocked.svg"
    blocked.mkdir()
    error = request(EXPORT, 15, export_request(blocked.name, "x"), ERROR)
    require(error.startswith(struct.pack("<H", 8) + string("Export.FileWriteFailed")),
            "Missing file-write diagnostic")
    require(blocked.is_dir() and set(directory.iterdir()) == {path, blocked}, "Stray export files")
    require(request(SHUTDOWN, 16) == b"", "Shutdown was not acknowledged")
    require(process.wait(timeout=5) == 0, "Engine failed to exit cleanly")
    require(not process.stdout.read() and not process.stderr.read(), "Unexpected engine output")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--engine", required=True, type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="mmcal-engine-") as directory:
        with subprocess.Popen([str(args.engine.resolve()), "--stdio"], cwd=directory,
                              stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE) as process:
            # パイプの同期読み取りが停止した場合も，子プロセスを残さず終了する。
            watchdog = threading.Timer(30, process.kill)
            watchdog.start()
            try:
                run_workflows(process, Path(directory))
            finally:
                watchdog.cancel()
                if process.poll() is None:
                    process.kill()
    print("Engine workflows passed (16 requests)")


if __name__ == "__main__":
    main()
