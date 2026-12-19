"""CLI for interactive review and membership-only exports."""

import json
import secrets
from contextlib import nullcontext
from functools import lru_cache
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlsplit

from twig.review.alignment_advisory import _alignment_advisory
from twig.cli.receipt import _Invocation
from twig.review.overview import _archived_record, _exclusion_events, _overview
from twig.review.session import (
    _export,
    _history,
    _import,
    _open,
    _save,
    _state,
    _writer,
)
from twig.review.trees import _preview, _tree
from twig.utils import TwigError
from twig.utils.provenance_schema import _atomic_json

_STATIC = {
    "index.html": "text/html",
    "review.js": "text/javascript",
    "tree-view.js": "text/javascript",
    "review.css": "text/css",
}


def _handler(args, data, version, token, live=None):
    db = args.session / "session.sqlite"
    groups = data["families"]
    receipts = {
        p.parent.name: p
        for path in data["pins"]
        if path.endswith("/family.json")
        and (p := Path(path)).parent.parent.name == "twig-post"
    }
    inventory = {
        g: _overview(f, data.get("species") is not None) for g, f in groups.items()
    }

    @lru_cache(maxsize=16)
    def exclusions(group):
        return _exclusion_events(receipts.get(group), data["pins"])

    frozen, frozen_version = data, version

    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *_args):
            pass

        def _send(self, status, body, ctype="application/json"):
            payload = (
                body
                if isinstance(body, bytes)
                else json.dumps(body, allow_nan=False).encode()
            )
            self.send_response(status)
            for key, value in (
                ("Content-Type", ctype + "; charset=utf-8"),
                ("Content-Length", str(len(payload))),
                ("Cache-Control", "no-store"),
                ("Referrer-Policy", "no-referrer"),
                ("X-Content-Type-Options", "nosniff"),
                (
                    "Content-Security-Policy",
                    "default-src 'self'; script-src 'self'; style-src 'self'; object-src 'none'; frame-ancestors 'none'; base-uri 'none'",
                ),
            ):
                self.send_header(key, value)
            self.end_headers()
            self.wfile.write(payload)

        def _request(self, write):
            with live.lock if live else nullcontext():
                self._dispatch(write)

        def _dispatch(self, write):
            data, version = frozen, frozen_version
            family_groups = groups
            sources = receipts
            try:
                host = self.headers.get("Host", "")
                if (
                    urlsplit("//" + host).hostname
                    not in {"localhost", "127.0.0.1", "::1"}
                    or self.headers.get("Origin", "http://" + host) != "http://" + host
                ):
                    return self._send(
                        403, {"error": "Loopback and same-origin requests required"}
                    )
                route = urlsplit(self.path).path
                static = "index.html" if route == "/" else route[1:]
                if not write and static in _STATIC:
                    return self._send(
                        200,
                        (Path(__file__).parent / static).read_bytes(),
                        _STATIC[static],
                    )
                if not secrets.compare_digest(
                    self.headers.get("Authorization", ""), "Bearer " + token
                ):
                    return self._send(
                        403,
                        {"error": "Open the private URL printed by twig review serve"},
                    )
                history = _history(db)
                state = _state(history)
                if not write and route == "/api/queue":
                    if live:
                        return self._send(
                            200, dict(**live._queue(history), reviewer=args.reviewer)
                        )
                    rows = []
                    for group, f in groups.items():
                        screen = (f["tree"] or {}).get("screen", {})
                        rows.append(
                            dict(
                                id=group,
                                **inventory[group],
                                flagged=bool(
                                    f["exceptions"] or inventory[group]["flagged_ids"]
                                ),
                                flags=screen.get("flags", []),
                                tree=screen.get("status", "unassessed"),
                                copies=len(f["seqs"]),
                                reviewed=group in state,
                            )
                        )
                    return self._send(
                        200,
                        dict(
                            groups=sorted(
                                rows,
                                key=lambda r: (
                                    "rescue_priority_review" not in r["issues"],
                                    not r["flagged"],
                                    r["id"],
                                ),
                            ),
                            evidence=version,
                            revision=len(history),
                            reviewer=args.reviewer,
                            outgroup=data["outgroup"],
                            species=data["species"],
                            coverage=data["policy"],
                            reference=data["reference"].get("assembly"),
                            reference_meta=data["reference"].get("metadata", {}),
                        ),
                    )
                if not write and route.startswith("/api/family/"):
                    group = route.split("/")[-1]
                    if live:
                        data, version, sources = live._context(group, history)
                        family_groups = data["families"]
                    return self._send(
                        200,
                        dict(
                            **family_groups[group],
                            alignment_advisory=_alignment_advisory(
                                family_groups[group]["seqs"],
                                family_groups[group]["copies"],
                            ),
                            evidence=version,
                            exclusions=_exclusion_events(sources[group], data["pins"])
                            if live
                            else exclusions(group),
                            state=data["state"] if live else state.get(group, {}),
                            revision=len(history),
                            history=[r for r in history if r["family"] == group],
                        ),
                    )
                if write:
                    length = int(self.headers.get("Content-Length", 0))
                    if (
                        not 0 < length <= 2_000_000
                        or self.headers.get_content_type() != "application/json"
                    ):
                        return self._send(
                            400, {"error": "Expected a bounded JSON request"}
                        )
                    body = json.loads(self.rfile.read(length))
                    if live:
                        if route == "/api/publish":
                            return self._send(
                                200, live._publish(body, history, args.reviewer)
                            )
                        if route == "/api/trees":
                            return self._send(200, live._register(body["path"]))
                        if route == "/api/decision":
                            rev = live._decide(
                                body["decision"]["family"], body, args.reviewer, history
                            )
                            return self._send(200, dict(revision=rev))
                        if route in {"/api/sequence", "/api/preview"}:
                            data, version, sources = live._context(
                                body["family"], history
                            )
                            family_groups = data["families"]
                    if route == "/api/sequence":
                        return self._send(
                            200,
                            _archived_record(
                                data, body["family"], body["transcript"], sources
                            ),
                        )
                    if route == "/api/decision":
                        revision = _save(
                            db,
                            data,
                            version,
                            args.reviewer,
                            body["revision"],
                            body["evidence"],
                            [body["decision"]],
                        )
                        return self._send(200, dict(revision=revision))
                    if route == "/api/preview":
                        f = family_groups[body["family"]]
                        root = body.get("root")
                        if root and f["copies"][root]["assembly"] != data["outgroup"]:
                            raise TwigError("Choose the specified outgroup assembly")
                        if not f["tree"]:
                            raise TwigError("Tree evidence unassessed")
                        projected = None
                        if data.get("species_newick"):
                            species = _tree(data["species_newick"])
                            present = {
                                f["copies"][p]["assembly"] for p in body["members"]
                            } & set(species.get_tip_labels())
                            if present:
                                projected = _preview(
                                    species,
                                    sorted(present),
                                    data["outgroup"]
                                    if data["outgroup"] in present
                                    else None,
                                )
                        return self._send(
                            200,
                            dict(
                                species=projected,
                                preview=_preview(
                                    _tree(f["tree"]["newick"]), body["members"], root
                                ),
                                rooted=bool(root),
                            ),
                        )
                self._send(404, {"error": "Unknown endpoint"})
            except (KeyError, TypeError, ValueError, OSError, TwigError) as exc:
                self._send(
                    409 if isinstance(exc, TwigError) else 400, {"error": str(exc)}
                )

        def do_GET(self):
            self._request(False)

        def do_POST(self):
            self._request(True)

    return Handler


def run_review(args):
    """Serve a loopback session, import decisions, or export a historical revision.

    Args
    ----
    args : argparse.Namespace
        Validated review subcommand options.

    Returns
    -------
    None
        Prints the SSH instructions, published directory, or new revision.

    Raises
    ------
    TwigError
        If inputs, decisions, evidence bindings, or session ownership are invalid.
    OSError
        If the session cannot be read, written or served.
    """
    invocation = _Invocation(args)
    if args.action in {"packet", "preview"}:
        from twig.review.packet import _packet, _preview

        print(_packet(args) if args.action == "packet" else _preview(args))
        return
    if args.action == "neighborhoods":
        from twig.review.native import _build_neighborhoods

        output = _build_neighborhoods(args)
        _atomic_json(
            output.parent / "invocation.json",
            {**invocation.fields(), "action": args.action},
        )
        print(output)
        return
    if args.action in {"worksheet", "apply", "screen", "export"}:
        if args.action == "export":
            if args.session is None:
                raise TwigError("Choose a review directory with -o")
            args.session = args.session.resolve()
            output = _export(args)
        elif args.action == "screen":
            from twig.treelab.tree_rescue_check import run_tree_rescue_check

            output = args.output.resolve()
            receipt = output.with_suffix(output.suffix + ".json")
            if receipt.exists() or receipt.is_symlink():
                raise TwigError(f"Choose a new output TSV: {receipt} already exists")
            output = run_tree_rescue_check(args)
        else:
            from twig.seqlab.align_review import run_align_review

            output = run_align_review(args)
        receipt = (
            output.with_suffix(output.suffix + ".json")
            if args.action == "screen"
            else output / "invocation.json"
        )
        _atomic_json(receipt, {**invocation.fields(), "action": args.action})
        print(output)
        return
    if args.session is None:
        raise TwigError("Choose a review directory with -o")
    args.session = args.session.resolve()
    if not args.reviewer.strip():
        raise TwigError("A reviewer name is required")
    with (
        _writer(args.session),
        invocation.record(
            args.session / "review.json",
            details={"action": args.action or "live"},
            history=True,
        ),
    ):
        if args.action == "import":
            print(_import(args))
            return
        live = None
        if args.action is None:
            from twig.review.live import _LiveReview

            live = _LiveReview(args)
            data, version = dict(families={}, pins={}), None
        else:
            data, version = _open(args)
        token = secrets.token_urlsafe(32)
        with ThreadingHTTPServer(
            ("127.0.0.1", args.port), _handler(args, data, version, token, live)
        ) as server:
            port = server.server_address[1]
            print(f"ssh -N -L {port}:127.0.0.1:{port} {args.ssh_host}", flush=True)
            print(f"http://127.0.0.1:{port}/#{token}", flush=True)
            server.serve_forever()
