"""Keep a foreground Funnel bound to the lifetime of its HTTP viewer."""
import os
import select
import signal
import socket
import subprocess
import sys


def guard(listener, prefix):
    # Keep a duplicate of the listening socket until the route is gone.
    # An unrelated service cannot acquire its port during shutdown.
    host,port = listener.getsockname()
    if host != "127.0.0.1":
        raise ValueError("Expected a loopback viewer")
    command = ["tailscale", "funnel", "--https=10000", "--set-path=" + prefix + "/",
               f"http://127.0.0.1:{port}"]
    with subprocess.Popen(command, start_new_session=True) as child:
        try:
            # The viewer holds the only writer. Even SIGKILL causes EOF.
            while child.poll() is None:
                if select.select([sys.stdin], [], [], 1)[0]:
                    return
            if child.returncode:
                raise subprocess.CalledProcessError(child.returncode, command)
        finally:
            # On macOS the CLI may be a shell wrapper around a second process.
            if child.poll() is None:
                try:
                    os.killpg(child.pid, signal.SIGTERM)
                except ProcessLookupError:
                    pass


if __name__ == "__main__":
    with socket.socket(fileno=int(sys.argv[1])) as listener:
        guard(listener, sys.argv[2])
