"""Execute external tools with isolated logs and process-group cancellation."""
import os
import signal
import subprocess


def run_command(argv, cwd, env, stdout, stderr):
    with open(stdout, 'w') as out, open(stderr, 'w') as err:
        proc = subprocess.Popen(argv, cwd=cwd, env=env, stdin=subprocess.DEVNULL,
                                stdout=out, stderr=err, start_new_session=True)
        try:
            return proc.wait()
        except BaseException:
            if proc.poll() is None:
                os.killpg(proc.pid, signal.SIGTERM)
                try: proc.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    os.killpg(proc.pid, signal.SIGKILL); proc.wait()
            raise
