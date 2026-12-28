"""First-run helper for the macOS source distribution. Standard library only."""

import argparse
import fcntl
import hashlib
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]
PINS = ROOT / "packaging/macos/requirements.txt"
SUPPORT = Path.home() / "Library/Application Support/scAtelier"


def confirm(question):
    return input(question + " [y/N] ").strip().lower() in {"y", "yes", "是"}


def fingerprint():
    digest = hashlib.sha256()
    for path in (PINS, ROOT / "pyproject.toml", ROOT / "docs/SOURCE_BASELINE.json"):
        digest.update(path.read_bytes())
    return digest.hexdigest()


def install(python):
    def run(*args):
        subprocess.run([str(python), "-I", *args], cwd=ROOT, check=True)

    print("2/3  安装分析环境 / Installing dependencies...", flush=True)
    pip = ("-m", "pip", "--isolated", "--disable-pip-version-check")
    options = ("install", "--no-input", "--retries", "5", "--timeout", "120")
    run(*pip, *options, "--upgrade", "pip>=26.2")
    run(*pip, *options, "-c", str(PINS), ".[full]")
    print("3/3  检查安装 / Checking installation...", flush=True)
    run(*pip, "check")
    run("-c", "from scatelier.gui.app import MainWindow; import scanpy, scrublet")


def prepare(support, *, unattended=False):
    key = fingerprint()
    support.mkdir(mode=0o700, parents=True, exist_ok=True)
    with (support / "setup.lock").open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError("安装正在进行 / Setup already running.") from exc
        ready = support / "current"
        if ready.is_file():
            name = ready.read_text().strip()
            if name.startswith("env-") and Path(name).name == name:
                env = support / name
                stamp = env / ".source"
                python = env / "bin/python"
                if stamp.is_file() and stamp.read_text() == key and os.access(python, os.X_OK):
                    return python, False

        if not unattended and not confirm(
            "在当前用户目录安装 scAtelier？首次约下载 660 MB。\n"
            "Install scAtelier for this user? First download: about 660 MB."
        ):
            return None, False
        if shutil.disk_usage(support).free < 4 * 1024**3:
            raise RuntimeError("请留出至少 4 GB 磁盘空间 / Allow at least 4 GB free.")
        print("1/3  创建独立环境 / Creating isolated environment...", flush=True)
        # A venv cannot safely be moved. Publish only a small pointer after checks pass.
        env = Path(tempfile.mkdtemp(prefix="env-", dir=support))
        python = env / "bin/python"
        try:
            subprocess.run([sys.executable, "-I", "-m", "venv", str(env)], check=True)
            install(python)
            (env / ".source").write_text(key)
            with tempfile.NamedTemporaryFile(dir=support, mode="w", delete=False) as handle:
                handle.write(env.name)
            os.replace(handle.name, ready)
        except BaseException:
            shutil.rmtree(env, ignore_errors=True)
            raise
        return python, True


def shortcut(desktop):
    try:
        (desktop / "scAtelier.command").symlink_to(ROOT / "scatelier.command")
    except FileExistsError:
        print("保留已有桌面入口 / Existing desktop item left unchanged.")
    except OSError:
        print("无法创建桌面入口，请从源码文件夹启动 / Launch from the source folder instead.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--install-only", action="store_true", help="Install without prompts, shortcuts or GUI.")
    args = parser.parse_args()
    if sys.platform != "darwin" or platform.machine() != "arm64" or sys.version_info[:2] != (3, 13):
        parser.error("Apple Silicon macOS + Python 3.13 required.")
    python, first = prepare(SUPPORT, unattended=args.install_only)
    if python is None or args.install_only:
        return
    if first and confirm("在桌面创建启动入口？ / Add a Desktop shortcut?"):
        shortcut(Path.home() / "Desktop")
    cli = [str(python), "-I", "-m", "scatelier.cli.main"]
    project = []
    demo = Path.home() / "scatelier-demo"
    if first and not demo.exists() and not demo.is_symlink() and confirm(
        "打开模拟数据示例？ / Start with a synthetic demo?"
    ):
        if subprocess.run([*cli, "demo", str(demo)]).returncode == 0:
            project.append(str(demo))
        else:
            print("示例生成失败，继续打开首页 / Demo unavailable; opening Home.")
    os.execv(python, [*cli, "studio", *project])


if __name__ == "__main__":
    try:
        main()
    except (KeyboardInterrupt, EOFError):
        sys.exit("已取消 / Cancelled.")
    except (OSError, RuntimeError, subprocess.CalledProcessError) as error:
        print(error, file=sys.stderr)
        sys.exit("检查网络、磁盘和编译工具后重新双击。\n"
                 "Check network, storage and Command Line Tools, then retry. See README.md.")
