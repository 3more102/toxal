"""Bounded retained output for a single desktop QProcess invocation.

The native protocols limit structured solve stdout to 4096 bytes and mesh
inspection stdout to 34 MiB. Stderr is diagnostic only, not a data channel.
A cap violation invalidates the invocation rather than parsing a prefix.
This bounds Python-retained output; Qt/OS may transiently buffer a read chunk.
"""

SOLVE_STDOUT_LIMIT = 4096
MESH_STDOUT_LIMIT = 34 * 1024 * 1024
DIAGNOSTIC_LIMIT = 64 * 1024


class ProcessCapture:
    """Separate byte limits, independent of stream chunking or arrival order."""

    def __init__(self, *, inspection=False):
        self.limits = {
            "stdout": MESH_STDOUT_LIMIT if inspection else SOLVE_STDOUT_LIMIT,
            "stderr": DIAGNOSTIC_LIMIT,
        }
        self._buffers = {stream: bytearray() for stream in self.limits}
        self.failure = None

    def append(self, stream, chunk):
        """Retain a chunk or fail closed without converting an oversized chunk."""
        limit = self.limits[stream]
        if self.failure is not None:
            return False
        data = self._buffers[stream]
        # QByteArray supports len() and bytes(), but do the size check first
        # so an oversized Qt read does not create a second large Python copy.
        if len(chunk) > limit - len(data):
            self.failure = f"Solver {stream} exceeded the {limit}-byte output limit."
            for buffer in self._buffers.values():
                buffer.clear()
            return False
        data.extend(bytes(chunk))
        return True

    def payload(self, stream):
        if self.failure is not None:
            raise ValueError(self.failure)
        return bytes(self._buffers[stream])
