"""Publish a committed research snapshot using GitHub's Git database API."""

import argparse
import base64
import io
import json
import os
import re
import subprocess
from time import sleep
from urllib.error import HTTPError
from urllib.request import Request, urlopen


def git(*args, input_data=None):
    return subprocess.run(["git", *args], input=input_data, stdout=subprocess.PIPE,
                          check=True).stdout


def github_token():
    env = {**os.environ, "GIT_TERMINAL_PROMPT": "0", "GCM_INTERACTIVE": "Never"}
    result = subprocess.run(
        ["git", "-c", "credential.interactive=never", "credential", "fill"],
        input="protocol=https\nhost=github.com\n\n", text=True, capture_output=True,
        env=env, timeout=20,
    )
    if result.returncode:
        raise RuntimeError("Git Credential Manager has no authenticated GitHub connection")
    fields = dict(line.split("=", 1) for line in result.stdout.splitlines() if "=" in line)
    if not fields.get("password"):
        raise RuntimeError("Git Credential Manager returned no GitHub token")
    return fields["password"]


class GitHub:
    def __init__(self, repository):
        self.url = f"https://api.github.com/repos/{repository}"
        self.headers = {
            "Authorization": f"Bearer {github_token()}",
            "Accept": "application/vnd.github+json", "X-GitHub-Api-Version": "2022-11-28",
            "Content-Type": "application/json", "User-Agent": "hadamard-mod512-research",
        }

    def call(self, path, method="GET", payload=None, allowed_errors=()):
        data = json.dumps(payload, ensure_ascii=False).encode("utf-8") if payload is not None else None
        request = Request(self.url + path, data=data, headers=self.headers, method=method)
        try:
            with urlopen(request, timeout=75) as response:
                return json.load(response)
        except HTTPError as error:
            if error.code in allowed_errors:
                return None
            reason = json.load(error).get("message", "GitHub rejected the request")
            raise RuntimeError(f"{method} {path}: HTTP {error.code}, {reason}") from None


def committed_files():
    files = {}
    for record in git("ls-tree", "-rz", "HEAD").split(b"\0"):
        if not record:
            continue
        header, path = record.split(b"\t", 1)
        mode, kind, sha = header.decode("ascii").split()
        name = path.decode("utf-8")
        if mode not in ("100644", "100755") or kind != "blob":
            raise ValueError(f"unsupported Git entry {name}")
        if name == "AGENTS.md" or name.startswith(("skills/", "data/sources/math74/")):
            raise ValueError(f"local-only entry in snapshot: {name}")
        files[name] = (mode, sha)
    return files


def read_blobs(hex_ids):
    ids = list(dict.fromkeys(hex_ids))
    raw = git("cat-file", "--batch", input_data="".join(f"{sha}\n" for sha in ids).encode())
    stream = io.BytesIO(raw)
    blobs = {}
    for expected in ids:
        sha, kind, size = stream.readline().split()
        if sha.decode() != expected or kind != b"blob":
            raise ValueError(f"invalid local blob {expected}")
        blobs[expected] = stream.read(int(size))
        if stream.read(1) != b"\n":
            raise ValueError(f"incomplete local blob {expected}")
    return blobs


def publish(repository, branch, initialize):
    origin = git("remote", "get-url", "origin").decode().strip().removesuffix(".git")
    if origin != "https://github.com/" + repository:
        raise ValueError(f"origin does not match the requested repository {repository}")
    api = GitHub(repository)
    remote = api.call("")
    if remote["full_name"] != repository or remote["default_branch"] != branch:
        raise ValueError("the remote project or default branch differs from the requested target")
    files = committed_files()
    local_tree = git("rev-parse", "HEAD^{tree}").decode().strip()
    author = {"name": git("config", "user.name").decode().strip(),
              "email": git("config", "user.email").decode().strip()}
    if not author["email"].endswith("@users.noreply.github.com"):
        raise ValueError("the GitHub snapshot requires a no-reply public commit address")
    ref = "/git/ref/heads/" + branch
    head = api.call(ref, allowed_errors=(404, 409))
    if head is None:
        if not initialize:
            raise RuntimeError("no published branch is available")
        _, readme = files["README.md"]
        content = base64.b64encode(read_blobs([readme])[readme]).decode()
        seed = api.call("/contents/README.md", "PUT", {
            "message": "Initialize research repository", "content": content,
            "branch": branch, "author": author, "committer": author,
        })
        remote_sha = seed["commit"]["sha"]
    else:
        remote_sha = head["object"]["sha"]
    remote_commit = api.call("/git/commits/" + remote_sha)
    remote_tree = remote_commit["tree"]["sha"]
    if remote_tree == local_tree:
        git("config", "--local", "research.publishedTree", local_tree)
        return remote_sha, local_tree
    raw = api.call("/git/trees/" + remote_tree + "?recursive=1")
    if raw["truncated"]:
        raise RuntimeError("the remote tree could not be read in full")
    remote_files = {item["path"]: (item["mode"], item["sha"]) for item in raw["tree"]
                    if item["type"] != "tree"}
    recorded = subprocess.run(["git", "config", "--local", "--get", "research.publishedTree"],
                              capture_output=True, text=True).stdout.strip()
    if remote_tree != recorded and not (
        initialize and remote_files == {"README.md": files["README.md"]}
    ):
        raise RuntimeError("the remote branch has changes outside the last published snapshot")
    changes = [(name, mode, sha) for name, (mode, sha) in files.items()
               if remote_files.get(name) != (mode, sha)]
    blobs = read_blobs(sha for _, _, sha in changes)
    entries = [{"path": name, "mode": mode, "type": "blob", "sha": None}
               for name, (mode, _) in remote_files.items() if name not in files]
    for name, mode, sha in changes:
        entry = {"path": name, "mode": mode, "type": "blob"}
        try:
            entry["content"] = blobs[sha].decode("utf-8")
        except UnicodeDecodeError:
            blob = api.call("/git/blobs", "POST", {
                "content": base64.b64encode(blobs[sha]).decode(), "encoding": "base64",
            })
            if blob["sha"] != sha:
                raise ValueError(f"GitHub changed the content of {name}")
            entry["sha"] = sha
        entries.append(entry)
    tree = api.call("/git/trees", "POST", {"base_tree": remote_tree, "tree": entries})
    if tree["sha"] != local_tree:
        raise ValueError("the GitHub tree differs from the local committed snapshot")
    message = git("log", "-1", "--format=%B").decode("utf-8").strip()
    commit = {
        "tree": local_tree, "parents": [remote_sha], "message": message,
        "author": author, "committer": author,
    }
    for attempt in range(5):
        try:
            updated = api.call("/git/commits", "POST", commit)
            break
        except RuntimeError as error:
            # The tree can be returned before it is visible to the commit endpoint.
            if "HTTP 422, Tree SHA does not exist" not in str(error) or attempt == 4:
                raise
            sleep(2**attempt)
    api.call("/git/refs/heads/" + branch, "PATCH", {"sha": updated["sha"], "force": False})
    if api.call(ref)["object"]["sha"] != updated["sha"]:
        raise RuntimeError("GitHub did not confirm the new branch head")
    git("config", "--local", "research.publishedTree", local_tree)
    return updated["sha"], local_tree


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repository")
    parser.add_argument("--initialize", action="store_true", help="Initialize a newly created empty repository")
    args = parser.parse_args()
    if not re.fullmatch(r"[A-Za-z0-9_.-]+/[A-Za-z0-9_.-]+", args.repository):
        parser.error("repository must use the owner/name form")
    head, tree = publish(args.repository, "main", args.initialize)
    print(f"https://github.com/{args.repository}/commit/{head}")
    print(f"Verified tree {tree}")


if __name__ == "__main__":
    main()
