#!/usr/bin/env python3
"""Patch DOCX to apply appendix heading styles based on hidden markers.

Usage:
  patch_appendix_docx.py input.docx
  patch_appendix_docx.py input.docx output.docx

If no args are provided, the script will try to read Quarto's
post-render output list from environment variables and patch all
`.docx` outputs.
"""
from __future__ import annotations

import os
import sys
import zipfile
import tempfile
import shutil
import copy
from pathlib import Path
import xml.etree.ElementTree as ET
import re
from typing import Iterable

NS = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
REL_NS = {"r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships"}
ET.register_namespace("w", NS["w"])
ET.register_namespace("r", REL_NS["r"])

MARKER_TO_STYLE = {
    "APPENDIX_H2": "AppendixHeading1",
    "APPENDIX_H3": "AppendixHeading2",
    "APPENDIX_H4": "AppendixHeading3",
    "APPENDIX_H5": "AppendixHeading4",
}

STYLE_NAME_HINTS = {
    "AppendixHeading1": "Appendix Heading 1",
    "AppendixHeading2": "Appendix Heading 2",
    "AppendixHeading3": "Appendix Heading 3",
    "AppendixHeading4": "Appendix Heading 4",
}

DOCX_HEADING1_STYLES = {"Heading1", "heading 1", "Heading 1"}
APPENDIX_HEADING1_STYLES = {"AppendixHeading1"}
DOCX_HEADING_STYLE_IDS = {f"Heading{i}" for i in range(1, 10)}
CROSSREF_PREFIXES = (
    "sec-",
    "fig-",
    "tbl-",
    "eq-",
    "lst-",
    "thm-",
    "lem-",
    "cor-",
    "prp-",
    "cnj-",
    "def-",
    "exm-",
    "exr-",
    "ch-",
    "apx-",
)
CITATION_PATTERN = re.compile(r"@([A-Za-z0-9_][A-Za-z0-9_:.#$%&+?/\-]*)")


def eprint(*args: object) -> None:
    print(*args, file=sys.stderr)


def _read_quarto_output_files() -> list[Path]:
    files: list[str] = []

    env_list = os.environ.get("QUARTO_PROJECT_OUTPUT_FILES")
    if env_list:
        # Some Quarto versions use newline-separated lists; others may use os.pathsep.
        if "\n" in env_list:
            files.extend([line for line in env_list.splitlines() if line.strip()])
        else:
            files.extend([p for p in env_list.split(os.pathsep) if p.strip()])

    env_file = os.environ.get("QUARTO_USE_FILE_FOR_PROJECT_OUTPUT_FILES")
    if not env_file:
        env_file = os.environ.get("QUARTO_PROJECT_OUTPUT_FILES_FILE")
    if env_file and Path(env_file).exists():
        try:
            contents = Path(env_file).read_text(encoding="utf-8")
            files.extend([line for line in contents.splitlines() if line.strip()])
        except Exception:
            pass

    # Fallback: common output dir
    if not files:
        out_dir = os.environ.get("QUARTO_PROJECT_OUTPUT_DIR")
        if out_dir and Path(out_dir).exists():
            files.extend(str(p) for p in Path(out_dir).rglob("*.docx"))
    # Fallback: common Quarto output locations relative to CWD
    if not files:
        cwd = Path.cwd()
        for candidate in (cwd / "_book", cwd / "_output", cwd):
            if candidate.exists():
                files.extend(str(p) for p in candidate.rglob("*.docx"))

    # De-dup while preserving order
    seen = set()
    out: list[Path] = []
    for f in files:
        p = Path(f)
        if p in seen:
            continue
        seen.add(p)
        out.append(p)
    return out


def _extract_citation_ids(text: str) -> set[str]:
    ids: set[str] = set()
    for match in CITATION_PATTERN.finditer(text):
        key = match.group(1).rstrip(".,;:")
        if any(key.startswith(prefix) for prefix in CROSSREF_PREFIXES):
            continue
        ids.add(key)
    return ids


def _citation_scopes(project_dir: Path) -> dict[str, set[str]]:
    scopes: dict[str, set[str]] = {}
    chapter_files = {
        "main": project_dir / "index.qmd",
        "appendix": project_dir / "Appendix.qmd",
    }
    for scope, path in chapter_files.items():
        if path.exists():
            scopes[scope] = _extract_citation_ids(path.read_text(encoding="utf-8"))
    return scopes


def _style_id_for_paragraph(p: ET.Element) -> str | None:
    ppr = p.find("w:pPr", NS)
    pstyle = ppr.find("w:pStyle", NS) if ppr is not None else None
    return pstyle.get(f"{{{NS['w']}}}val") if pstyle is not None else None


def _top_level_text(elem: ET.Element) -> str:
    texts = []
    for t in elem.findall(".//w:t", NS):
        if t.text:
            texts.append(t.text)
    return "".join(texts)


def _normalize_heading_text(text: str) -> str:
    stripped = text.strip()
    return re.sub(r"^\d+(?:\.\d+)*\.\s*", "", stripped).strip().lower()


def _filter_docx_bibliographies(root: ET.Element, citation_scopes: dict[str, set[str]], debug: bool = False) -> int:
    body = root.find("w:body", NS)
    if body is None or not citation_scopes:
        return 0

    children = list(body)
    sections: list[tuple[str, int, int]] = []
    in_appendix = False

    i = 0
    while i < len(children):
        node = children[i]
        if node.tag != f"{{{NS['w']}}}p":
            i += 1
            continue

        text = _normalize_heading_text(_top_level_text(node))
        style_id = _style_id_for_paragraph(node)

        if style_id in DOCX_HEADING1_STYLES and text == "appendix":
            in_appendix = True
            i += 1
            continue

        is_references = text == "references" and (
            style_id in DOCX_HEADING1_STYLES or style_id in APPENDIX_HEADING1_STYLES
        )
        if not is_references:
            i += 1
            continue

        scope = "appendix" if in_appendix or style_id in APPENDIX_HEADING1_STYLES else "main"
        start = i + 1
        end = start
        seen_bibliography = False
        while end < len(children):
            child = children[end]
            if child.tag == f"{{{NS['w']}}}p":
                child_style = _style_id_for_paragraph(child)
                if child_style == "Bibliography":
                    seen_bibliography = True
                    end += 1
                    continue
                if seen_bibliography:
                    break
                end += 1
                continue
            if child.tag in (f"{{{NS['w']}}}bookmarkStart", f"{{{NS['w']}}}bookmarkEnd"):
                end += 1
                continue
            if seen_bibliography:
                break
            end += 1

        sections.append((scope, start, end))
        i = end

    removed = 0
    for scope, start, end in reversed(sections):
        allowed = citation_scopes.get(scope)
        if not allowed:
            continue

        section_nodes = children[start:end]
        filtered: list[ET.Element] = []
        k = 0
        while k < len(section_nodes):
            node = section_nodes[k]
            if node.tag == f"{{{NS['w']}}}bookmarkStart":
                name = node.get(f"{{{NS['w']}}}name")
                if name == "refs":
                    filtered.append(node)
                    k += 1
                    continue
                if name and name.startswith("ref-"):
                    entry_id = name[4:]
                    entry_nodes = [node]
                    k += 1
                    while k < len(section_nodes):
                        next_node = section_nodes[k]
                        next_name = (
                            next_node.get(f"{{{NS['w']}}}name")
                            if next_node.tag == f"{{{NS['w']}}}bookmarkStart"
                            else None
                        )
                        if next_name and next_name.startswith("ref-"):
                            break
                        entry_nodes.append(next_node)
                        k += 1
                    if entry_id in allowed:
                        filtered.extend(entry_nodes)
                    else:
                        removed += 1
                    continue
            filtered.append(node)
            k += 1

        for node in section_nodes:
            body.remove(node)
        for offset, node in enumerate(filtered):
            body.insert(start + offset, node)
        if debug:
            eprint(f"Filtered {scope} bibliography: kept {len(filtered)} XML nodes")

    return removed


def _strip_main_heading_numbering(styles_xml: bytes, numbering_xml: bytes | None, debug: bool = False) -> tuple[bytes, bytes | None, int]:
    styles_root = ET.fromstring(styles_xml)
    removed = 0

    for style in styles_root.findall("w:style", NS):
        style_id = style.get(f"{{{NS['w']}}}styleId")
        if style_id not in DOCX_HEADING_STYLE_IDS:
            continue
        ppr = style.find("w:pPr", NS)
        if ppr is None:
            continue
        numpr = ppr.find("w:numPr", NS)
        if numpr is not None:
            ppr.remove(numpr)
            removed += 1
            if debug:
                eprint(f"Removed numbering from style {style_id}")

    new_numbering_xml = numbering_xml
    if numbering_xml:
        numbering_root = ET.fromstring(numbering_xml)
        for lvl in numbering_root.findall(".//w:lvl", NS):
            pstyle = lvl.find("w:pStyle", NS)
            if pstyle is None:
                continue
            val = pstyle.get(f"{{{NS['w']}}}val")
            if val in DOCX_HEADING_STYLE_IDS:
                lvl.remove(pstyle)
                removed += 1
                if debug:
                    eprint(f"Removed numbering mapping for style {val}")
        new_numbering_xml = ET.tostring(numbering_root, encoding="utf-8", xml_declaration=True)

    return (
        ET.tostring(styles_root, encoding="utf-8", xml_declaration=True),
        new_numbering_xml,
        removed,
    )


def _patch_document_xml(
    xml_bytes: bytes,
    citation_scopes: dict[str, set[str]] | None = None,
    hyperlink_targets: dict[str, str] | None = None,
    debug: bool = False,
) -> tuple[bytes, int]:
    root = ET.fromstring(xml_bytes)
    patched = 0
    caption_patched = 0

    def strip_leading_number(p: ET.Element) -> None:
        runs = []
        for r in p.findall("w:r", NS):
            t = r.find("w:t", NS)
            if t is not None and t.text:
                runs.append((r, t))
        if not runs:
            return
        full = "".join(t.text for _, t in runs)
        stripped = full.lstrip()
        if not stripped:
            return
        leading_ws = len(full) - len(stripped)
        parts = stripped.split(None, 1)
        if not parts:
            return
        token = parts[0]
        match = re.fullmatch(r"(?:[A-Z]\.\d+(?:\.\d+)*|\d+\.\d+(?:\.\d+)*)", token)
        if not match:
            return
        # remove token + following whitespace
        after = stripped[len(token):]
        ws = 0
        for ch in after:
            if ch.isspace() or ch == "\u00A0":
                ws += 1
            else:
                break
        remaining = leading_ws + len(token) + ws
        if debug:
            eprint(f"Stripping section prefix '{full[:remaining]}'")
        for r, t in runs:
            if remaining <= 0:
                break
            text = t.text or ""
            if remaining >= len(text):
                remaining -= len(text)
                t.text = ""
            else:
                t.text = text[remaining:]
                remaining = 0
        # Remove empty runs left behind by stripping.
        for r, t in runs:
            if (t.text or "") == "":
                p.remove(r)

    def get_paragraph_text(p: ET.Element) -> str:
        texts = []
        for t in p.findall(".//w:t", NS):
            if t.text:
                texts.append(t.text)
        return "".join(texts)

    def set_paragraph_text(p: ET.Element, new_text: str) -> None:
        runs = []
        for r in p.findall("w:r", NS):
            t = r.find("w:t", NS)
            if t is not None:
                runs.append((r, t))
        if not runs:
            # create a run if none exist
            r = ET.SubElement(p, f"{{{NS['w']}}}r")
            t = ET.SubElement(r, f"{{{NS['w']}}}t")
            t.text = new_text
            return

        remaining = new_text
        for r, t in runs:
            if remaining == "":
                t.text = ""
                continue
            original_len = len(t.text or "")
            if original_len == 0:
                t.text = ""
                continue
            t.text = remaining[:original_len]
            remaining = remaining[original_len:]
        if remaining:
            # append remaining text in a new run
            r = ET.SubElement(p, f"{{{NS['w']}}}r")
            t = ET.SubElement(r, f"{{{NS['w']}}}t")
            t.text = remaining

    def paragraph_text(p: ET.Element) -> str:
        return "".join(t.text for t in p.findall(".//w:t", NS) if t.text)

    def hyperlink_bookmark(h: ET.Element) -> str | None:
        anchor = h.get(f"{{{NS['w']}}}anchor")
        if anchor:
            return anchor
        rid = h.get(f"{{{REL_NS['r']}}}id")
        if not rid or not hyperlink_targets:
            return None
        target = hyperlink_targets.get(rid, "").strip()
        if target.startswith("@") or target.startswith("#"):
            return target[1:]
        if "#" in target:
            fragment = target.split("#", 1)[1].strip()
            if fragment:
                return fragment
        return None

    def pageref_runs(bookmark: str, display_text: str = "1") -> list[ET.Element]:
        runs: list[ET.Element] = []

        r_begin = ET.Element(f"{{{NS['w']}}}r")
        ET.SubElement(
            r_begin,
            f"{{{NS['w']}}}fldChar",
            {f"{{{NS['w']}}}fldCharType": "begin", f"{{{NS['w']}}}dirty": "true"},
        )
        runs.append(r_begin)

        r_instr = ET.Element(f"{{{NS['w']}}}r")
        instr = ET.SubElement(r_instr, f"{{{NS['w']}}}instrText")
        instr.set("{http://www.w3.org/XML/1998/namespace}space", "preserve")
        instr.text = f" PAGEREF {bookmark} \\\\h "
        runs.append(r_instr)

        r_sep = ET.Element(f"{{{NS['w']}}}r")
        ET.SubElement(r_sep, f"{{{NS['w']}}}fldChar", {f"{{{NS['w']}}}fldCharType": "separate"})
        runs.append(r_sep)

        r_text = ET.Element(f"{{{NS['w']}}}r")
        t = ET.SubElement(r_text, f"{{{NS['w']}}}t")
        t.text = display_text
        runs.append(r_text)

        r_end = ET.Element(f"{{{NS['w']}}}r")
        ET.SubElement(r_end, f"{{{NS['w']}}}fldChar", {f"{{{NS['w']}}}fldCharType": "end"})
        runs.append(r_end)

        return runs

    appendix_style_ids = set(MARKER_TO_STYLE.values())

    in_appendix = False
    appendix_letter = None
    appendix_index = 0
    lvl2 = lvl3 = lvl4 = 0
    caption_counters = {"Table": 0, "Figure": 0}
    caption_map = {"Table": {}, "Figure": {}}
    global_caption_map = {}
    section_label_map = {}

    caption_re = re.compile(r"^(Table|Figure)[\u00A0 ]+(\d+(?:\.\d+)*)")

    for p in root.findall(".//w:p", NS):
        found_marker = None
        # Scan runs for markers.
        for r in list(p.findall("w:r", NS)):
            t = r.find("w:t", NS)
            if t is None or t.text is None:
                continue
            marker = t.text.strip()
            if marker in MARKER_TO_STYLE:
                found_marker = marker
                # Remove the entire run containing the marker.
                p.remove(r)

        if not found_marker:
            # If this paragraph already has an appendix style (e.g., rerun),
            # still strip any leading section numbering.
            ppr = p.find("w:pPr", NS)
            if ppr is not None:
                pstyle = ppr.find("w:pStyle", NS)
                if pstyle is not None:
                    current = pstyle.get(f"{{{NS['w']}}}val")
                    if current in appendix_style_ids:
                        strip_leading_number(p)
            continue

        style_id = MARKER_TO_STYLE[found_marker]
        if debug:
            eprint(f"Applying {style_id} to paragraph")

        ppr = p.find("w:pPr", NS)
        if ppr is None:
            ppr = ET.Element(f"{{{NS['w']}}}pPr")
            p.insert(0, ppr)

        pstyle = ppr.find("w:pStyle", NS)
        if pstyle is None:
            pstyle = ET.SubElement(ppr, f"{{{NS['w']}}}pStyle")

        pstyle.set(f"{{{NS['w']}}}val", style_id)
        # Remove any leading section number injected by Quarto numbering.
        strip_leading_number(p)
        patched += 1

    # Second pass: update appendix caption numbering + in-text references
    # and build a map of appendix section bookmarks -> appendix-style labels.
    body = root.find("w:body", NS)
    pending_bookmarks = []

    if body is None:
        return ET.tostring(root, encoding="utf-8", xml_declaration=True), patched

    # Traverse the full body tree in document order so captions nested inside
    # tables are processed too. Quarto often emits table captions as paragraphs
    # inside table cells in DOCX output.
    for node in body.iter():
        if node.tag == f"{{{NS['w']}}}bookmarkStart":
            if in_appendix:
                name = node.get(f"{{{NS['w']}}}name")
                if name and not name.startswith(("fig-", "tbl-", "_")):
                    pending_bookmarks.append(name)
            continue

        if node.tag != f"{{{NS['w']}}}p":
            continue

        p = node
        ppr = p.find("w:pPr", NS)
        pstyle = ppr.find("w:pStyle", NS) if ppr is not None else None
        style_id = pstyle.get(f"{{{NS['w']}}}val") if pstyle is not None else None

        text = get_paragraph_text(p)
        normalized_text = _normalize_heading_text(text)
        if not text:
            continue

        # Detect appendix boundary (level-1 heading titled 'Appendix')
        if style_id in ("Heading1", "heading 1", "Heading 1") and normalized_text == "appendix":
            in_appendix = True
            pending_bookmarks = []
            appendix_letter = None
            appendix_index = 0
            lvl2 = lvl3 = lvl4 = 0
            caption_counters = {"Table": 0, "Figure": 0}
            caption_map = {"Table": {}, "Figure": {}}
            continue

        if not in_appendix:
            continue

        # Track current appendix letter based on Appendix Heading 1
        if style_id == "AppendixHeading1":
            appendix_index += 1
            appendix_letter = chr(ord("A") + appendix_index - 1)
            lvl2 = lvl3 = lvl4 = 0
            caption_counters = {"Table": 0, "Figure": 0}
            caption_map = {"Table": {}, "Figure": {}}

        if not appendix_letter:
            continue

        # Build section label for appendix headings
        section_label = None
        if style_id == "AppendixHeading1":
            section_label = f"{appendix_letter}"
        elif style_id == "AppendixHeading2":
            lvl2 += 1
            lvl3 = lvl4 = 0
            section_label = f"{appendix_letter}.{lvl2}"
        elif style_id == "AppendixHeading3":
            lvl3 += 1
            lvl4 = 0
            section_label = f"{appendix_letter}.{lvl2}.{lvl3}"
        elif style_id == "AppendixHeading4":
            lvl4 += 1
            section_label = f"{appendix_letter}.{lvl2}.{lvl3}.{lvl4}"

        if section_label:
            # capture any section bookmarks on this paragraph, plus any pending ones
            local_bookmarks = [
                b.get(f"{{{NS['w']}}}name")
                for b in p.findall("w:bookmarkStart", NS)
            ]
            for name in pending_bookmarks + [
                b for b in local_bookmarks if b and not b.startswith(("fig-", "tbl-", "_"))
            ]:
                section_label_map[name] = section_label
            pending_bookmarks = []
        else:
            pending_bookmarks = []

        new_text = text

        # Caption line?
        m = caption_re.match(text)
        if m:
            label = m.group(1)
            old_num = m.group(2)
            caption_counters[label] += 1
            new_num = f"{appendix_letter}.{caption_counters[label]}"
            caption_map[label][old_num] = new_num
            global_caption_map[(label, old_num)] = f"{label}\u00A0{new_num}"
            if debug:
                eprint(f"Caption match: '{text[:80]}' -> {label} {new_num}")
            new_text = re.sub(
                r"^(%s)[\u00A0 ]+%s" % (label, re.escape(old_num)),
                f"{label} {new_num}",
                new_text,
                count=1,
            )

        # Update plain-text references in appendix using known mappings; skip
        # paragraphs containing hyperlinks because pass 3 relabels links cleanly
        # by anchor and set_paragraph_text() would otherwise scramble hyperlink runs.
        if p.find("w:hyperlink", NS) is None:
            for label, mapping in caption_map.items():
                for old_num, new_num in mapping.items():
                    new_text = re.sub(
                        r"\b%s[\u00A0 ]+%s\b" % (label, re.escape(old_num)),
                        f"{label} {new_num}",
                        new_text,
                    )

        if new_text != text:
            set_paragraph_text(p, new_text)
            caption_patched += 1

    # Third pass: update section and caption crossref hyperlink text in appendix
    ref_re = re.compile(r"^(Table|Figure)[\u00A0 ]+(\d+(?:\.\d+)*)$")
    for h in root.findall(".//w:hyperlink", NS):
        anchor = h.get(f"{{{NS['w']}}}anchor")
        current = "".join(t.text for t in h.findall(".//w:t", NS) if t.text)
        if not anchor or not current:
            continue
        new_text = None
        if anchor in section_label_map:
            label = section_label_map[anchor]
            if "section" in current.lower():
                new_text = f"Section {label}"
            else:
                new_text = label
        else:
            m_ref = ref_re.match(current.strip())
            if m_ref and (m_ref.group(1), m_ref.group(2)) in global_caption_map:
                new_text = global_caption_map[(m_ref.group(1), m_ref.group(2))]
        if not new_text or new_text == current:
            continue
        # replace hyperlink text runs
        runs = h.findall(".//w:r", NS)
        if not runs:
            continue
        first = True
        for r in runs:
            t = r.find("w:t", NS)
            if t is None:
                continue
            if first:
                t.text = new_text
                first = False
            else:
                t.text = ""

    # Fallback: update any remaining section references that point to known anchors
    for h in root.findall(".//w:hyperlink", NS):
        anchor = h.get(f"{{{NS['w']}}}anchor")
        if not anchor or anchor not in section_label_map:
            continue
        label = section_label_map[anchor]
        current = "".join(t.text for t in h.findall(".//w:t", NS) if t.text)
        if not current:
            continue
        if "section" not in current.lower():
            continue
        # ensure the numeric part is replaced even if runs are split oddly
        new_text = f"Section {label}"
        runs = h.findall(".//w:r", NS)
        if not runs:
            continue
        first = True
        for r in runs:
            t = r.find("w:t", NS)
            if t is None:
                continue
            if first:
                t.text = new_text
                first = False
            else:
                t.text = ""

    # Fourth pass: convert PRISMA checklist "Location Reported" cells to PAGEREF
    # fields so Word can show page numbers for section bookmarks.
    prisma_rows_patched = 0
    for tbl in root.findall(".//w:tbl", NS):
        rows = tbl.findall("w:tr", NS)
        if not rows:
            continue
        header_cells = rows[0].findall("w:tc", NS)
        header = [paragraph_text(tc).strip() for tc in header_cells]
        if header[:4] != ["Section", "Item", "Description", "Location Reported"]:
            continue

        for row in rows[1:]:
            cells = row.findall("w:tc", NS)
            if len(cells) < 4:
                continue
            location_cell = cells[3]
            for p in location_cell.findall("w:p", NS):
                children = list(p)
                hyperlinks = [child for child in children if child.tag == f"{{{NS['w']}}}hyperlink"]
                if not hyperlinks:
                    continue

                new_children: list[ET.Element] = []
                for child in children:
                    if child.tag == f"{{{NS['w']}}}pPr":
                        new_children.append(copy.deepcopy(child))
                        continue
                    if child.tag == f"{{{NS['w']}}}hyperlink":
                        bookmark = hyperlink_bookmark(child)
                        if bookmark:
                            display = "".join(t.text for t in child.findall(".//w:t", NS) if t.text) or "1"
                            new_children.extend(pageref_runs(bookmark, display_text=display))
                            prisma_rows_patched += 1
                        else:
                            new_children.append(copy.deepcopy(child))
                        continue
                    if child.tag == f"{{{NS['w']}}}r":
                        new_children.append(copy.deepcopy(child))
                        continue
                    new_children.append(copy.deepcopy(child))

                for child in list(p):
                    p.remove(child)
                for child in new_children:
                    p.append(child)
        break

    if debug:
        eprint(f"Caption paragraphs updated: {caption_patched}")
        eprint(f"PRISMA PAGEREF fields inserted: {prisma_rows_patched}")
    patched += prisma_rows_patched

    if citation_scopes:
        removed = _filter_docx_bibliographies(root, citation_scopes, debug=debug)
        patched += removed
        if debug:
            eprint(f"Bibliography entries removed: {removed}")

    patched += _fit_figure_tables(root, debug=debug)

    return ET.tostring(root, encoding="utf-8", xml_declaration=True), patched


def _fit_figure_tables(root: ET.Element, debug: bool = False) -> int:
    """Expand Quarto figure layout tables to full text width and scale drawings to fit cells/pages."""
    w_ns = f"{{{NS['w']}}}"
    wp_ns = "{http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing}"
    a_ns = "{http://schemas.openxmlformats.org/drawingml/2006/main}"

    # Portrait page usable area: 8.5x11 in with 1 in margins -> 6.5 in wide, 8.2 in max image height
    max_table_dxa = int(6.5 * 1440)  # 9360 twips
    max_height_emu = int(8.2 * 914400)
    dxa_to_emu = 635  # 914400 / 1440

    def rescale_drawing(drawing: ET.Element, max_w_emu: int, max_h_emu: int) -> bool:
        extent = drawing.find(f".//{wp_ns}extent")
        if extent is None:
            return False
        cx = int(extent.get("cx", "0"))
        cy = int(extent.get("cy", "0"))
        if cx <= 0 or cy <= 0:
            return False
        scale = min(1.0, max_w_emu / cx, max_h_emu / cy)
        if scale >= 0.999:
            return False
        new_cx = int(round(cx * scale))
        new_cy = int(round(cy * scale))
        extent.set("cx", str(new_cx))
        extent.set("cy", str(new_cy))
        for ext in drawing.findall(f".//{a_ns}xfrm/{a_ns}ext"):
            ext.set("cx", str(new_cx))
            ext.set("cy", str(new_cy))
        return True

    changes = 0
    for tbl in root.findall(f".//{w_ns}tbl"):
        drawings = tbl.findall(f".//{w_ns}drawing")
        if not drawings:
            continue
        grid_cols = tbl.findall(f"./{w_ns}tblGrid/{w_ns}gridCol")
        if not grid_cols:
            continue
        ncols = len(grid_cols)
        col_dxa = max_table_dxa // ncols
        for gc in grid_cols:
            if int(gc.get(f"{w_ns}w", "0")) != col_dxa:
                gc.set(f"{w_ns}w", str(col_dxa))
                changes += 1
        tbl_w = tbl.find(f"./{w_ns}tblPr/{w_ns}tblW")
        if tbl_w is not None:
            tbl_w.set(f"{w_ns}type", "dxa")
            tbl_w.set(f"{w_ns}w", str(col_dxa * ncols))
        max_w_emu = col_dxa * dxa_to_emu
        for d in drawings:
            if rescale_drawing(d, max_w_emu, max_height_emu):
                changes += 1

    if debug:
        eprint(f"Figure table/drawing adjustments: {changes}")
    return changes


def _hyperlink_targets(rels_xml: bytes | None) -> dict[str, str]:
    if not rels_xml:
        return {}
    root = ET.fromstring(rels_xml)
    targets: dict[str, str] = {}
    for rel in root:
        rel_id = rel.get("Id")
        target = rel.get("Target")
        if rel_id and target:
            targets[rel_id] = target
    return targets


def _set_update_fields(settings_xml: bytes | None) -> tuple[bytes | None, int]:
    if not settings_xml:
        return None, 0
    root = ET.fromstring(settings_xml)
    existing = root.find("w:updateFields", NS)
    if existing is not None:
        existing.set(f"{{{NS['w']}}}val", "true")
        return ET.tostring(root, encoding="utf-8", xml_declaration=True), 1
    elem = ET.Element(f"{{{NS['w']}}}updateFields")
    elem.set(f"{{{NS['w']}}}val", "true")
    root.append(elem)
    return ET.tostring(root, encoding="utf-8", xml_declaration=True), 1


def _prune_unused_media(
    document_xml: bytes,
    other_files: dict[str, bytes],
) -> dict[str, bytes]:
    """Return a copy of other_files with unreferenced word/media/* entries and rels removed."""
    rels_key = "word/_rels/document.xml.rels"
    if rels_key not in other_files:
        return dict(other_files)

    used_rids: set[str] = set(re.findall(r'"(rId\d+)"', document_xml.decode("utf-8", "ignore")))
    for name, data in other_files.items():
        if name.endswith(".xml") and not name.endswith(".rels"):
            used_rids.update(re.findall(r'"(rId\d+)"', data.decode("utf-8", "ignore")))

    rels_root = ET.fromstring(other_files[rels_key])
    pkg_rel_ns = rels_root.tag.split("}")[0] + "}" if "}" in rels_root.tag else ""
    ET.register_namespace("", pkg_rel_ns.strip("{}"))

    kept_media: set[str] = set()
    to_remove: list[ET.Element] = []
    for rel in list(rels_root):
        target = rel.get("Target", "")
        rid = rel.get("Id", "")
        if target.startswith("media/"):
            if rid in used_rids:
                kept_media.add(f"word/{target}")
            else:
                to_remove.append(rel)

    for rel in to_remove:
        rels_root.remove(rel)

    pruned: dict[str, bytes] = {}
    for name, data in other_files.items():
        if name == rels_key:
            pruned[name] = ET.tostring(rels_root, encoding="utf-8", xml_declaration=True)
        elif name.startswith("word/media/") and name not in kept_media:
            continue
        else:
            pruned[name] = data
    return pruned


def _write_docx(dest: Path, document_xml: bytes, other_files: dict[str, bytes]) -> None:
    pruned = _prune_unused_media(document_xml, other_files)
    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td) / "out.docx"
        with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as z:
            z.writestr("word/document.xml", document_xml)
            for name, data in pruned.items():
                z.writestr(name, data)
        shutil.copyfile(tmp, dest)


def _apply_ajp_styles(styles_xml: bytes, is_manuscript: bool = True) -> bytes:
    """Apply Times New Roman, black typography matching AJP PDF style."""
    w_ns = f"{{{NS['w']}}}"
    root = ET.fromstring(styles_xml)

    def set_font_and_color(rpr: ET.Element, sz: int, bold: bool | None = None, underline: bool = False) -> None:
        for tag in ("rFonts", "sz", "szCs", "color", "b", "bCs", "u"):
            el = rpr.find(f"{w_ns}{tag}")
            if el is not None:
                rpr.remove(el)
        ET.SubElement(
            rpr,
            f"{w_ns}rFonts",
            {
                f"{w_ns}ascii": "Times New Roman",
                f"{w_ns}hAnsi": "Times New Roman",
                f"{w_ns}cs": "Times New Roman",
                f"{w_ns}eastAsia": "Times New Roman",
            },
        )
        ET.SubElement(rpr, f"{w_ns}color", {f"{w_ns}val": "000000"})
        ET.SubElement(rpr, f"{w_ns}sz", {f"{w_ns}val": str(sz)})
        ET.SubElement(rpr, f"{w_ns}szCs", {f"{w_ns}val": str(sz)})
        if bold is True:
            ET.SubElement(rpr, f"{w_ns}b")
            ET.SubElement(rpr, f"{w_ns}bCs")
        elif bold is False:
            ET.SubElement(rpr, f"{w_ns}b", {f"{w_ns}val": "0"})
            ET.SubElement(rpr, f"{w_ns}bCs", {f"{w_ns}val": "0"})
        if underline:
            ET.SubElement(rpr, f"{w_ns}u", {f"{w_ns}val": "single"})

    def set_spacing(ppr: ET.Element, line: int, before: int = 0, after: int = 120) -> None:
        sp = ppr.find(f"{w_ns}spacing")
        if sp is None:
            sp = ET.SubElement(ppr, f"{w_ns}spacing")
        for attr in list(sp.attrib):
            del sp.attrib[attr]
        sp.set(f"{w_ns}before", str(before))
        sp.set(f"{w_ns}after", str(after))
        sp.set(f"{w_ns}line", str(line))
        sp.set(f"{w_ns}lineRule", "auto")

    body_sz = 24 if is_manuscript else 22
    body_line = 480 if is_manuscript else 276

    doc_defaults = root.find(f"{w_ns}docDefaults")
    if doc_defaults is not None:
        rpr_def = doc_defaults.find(f"{w_ns}rPrDefault/{w_ns}rPr")
        if rpr_def is not None:
            set_font_and_color(rpr_def, body_sz)
        ppr_def = doc_defaults.find(f"{w_ns}pPrDefault/{w_ns}pPr")
        if ppr_def is not None:
            set_spacing(ppr_def, body_line, before=0, after=120)

    style_specs: dict[str, tuple[int, bool | None, int, int, int]] = (
        {
            "Normal": (24, None, 480, 0, 120),
            "BodyText": (24, None, 480, 0, 120),
            "FirstParagraph": (24, None, 480, 0, 120),
            "Compact": (24, None, 480, 0, 80),
            "Heading1": (24, True, 480, 120, 120),
            "Heading2": (24, True, 480, 120, 80),
            "Heading3": (24, True, 480, 120, 80),
            "Heading4": (24, True, 480, 80, 60),
            "Title": (28, True, 480, 0, 120),
            "Bibliography": (24, False, 240, 0, 160),
            "Caption": (24, False, 480, 120, 120),
            "ImageCaption": (24, False, 480, 120, 120),
            "TableCaption": (24, False, 480, 120, 120),
            "FootnoteText": (20, None, 240, 0, 60),
        }
        if is_manuscript
        else {
            "Normal": (22, None, 276, 0, 100),
            "BodyText": (22, None, 276, 0, 100),
            "FirstParagraph": (22, None, 276, 0, 100),
            "Compact": (22, None, 240, 0, 60),
            "Heading1": (28, True, 276, 240, 100),
            "Heading2": (26, True, 276, 200, 80),
            "Heading3": (24, True, 276, 160, 60),
            "Heading4": (22, True, 276, 120, 40),
            "Heading5": (22, True, 276, 100, 40),
            "AppendixHeading1": (26, True, 276, 200, 80),
            "AppendixHeading2": (24, True, 276, 160, 60),
            "AppendixHeading3": (22, True, 276, 120, 40),
            "AppendixHeading4": (22, True, 276, 100, 40),
            "Title": (30, True, 276, 0, 160),
            "Bibliography": (20, False, 240, 0, 100),
            "Caption": (20, False, 240, 80, 80),
            "ImageCaption": (20, False, 240, 80, 80),
            "TableCaption": (20, False, 240, 80, 80),
        }
    )

    for st in root.findall(f"{w_ns}style"):
        sid = st.get(f"{w_ns}styleId", "")
        if sid not in style_specs:
            continue
        sz, bold, line, before, after = style_specs[sid]
        rpr = st.find(f"{w_ns}rPr")
        if rpr is None:
            rpr = ET.SubElement(st, f"{w_ns}rPr")
        set_font_and_color(rpr, sz, bold=bold)
        ppr = st.find(f"{w_ns}pPr")
        if ppr is None:
            ppr = ET.SubElement(st, f"{w_ns}pPr")
        set_spacing(ppr, line, before=before, after=after)
        if is_manuscript and sid in ("Caption", "ImageCaption", "TableCaption"):
            jc = ppr.find(f"{w_ns}jc")
            if jc is None:
                jc = ET.SubElement(ppr, f"{w_ns}jc")
            jc.set(f"{w_ns}val", "left")

    return ET.tostring(root, encoding="utf-8", xml_declaration=True)


def _add_page_number_footer(
    document_xml: bytes,
    other_files: dict[str, bytes],
) -> tuple[bytes, dict[str, bytes]]:
    """Add bottom-right Times New Roman 12pt page numbers to all sections."""
    w_ns = f"{{{NS['w']}}}"
    r_ns = f"{{{REL_NS['r']}}}"
    files = dict(other_files)

    footer_name = "word/footer1.xml"
    footer_xml = (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
        '<w:ftr xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
        "<w:p>"
        '<w:pPr><w:jc w:val="right"/></w:pPr>'
        '<w:r><w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:cs="Times New Roman"/>'
        '<w:color w:val="000000"/><w:sz w:val="24"/><w:szCs w:val="24"/></w:rPr>'
        '<w:fldChar w:fldCharType="begin"/></w:r>'
        '<w:r><w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:cs="Times New Roman"/>'
        '<w:color w:val="000000"/><w:sz w:val="24"/><w:szCs w:val="24"/></w:rPr>'
        '<w:instrText xml:space="preserve"> PAGE </w:instrText></w:r>'
        '<w:r><w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:cs="Times New Roman"/>'
        '<w:color w:val="000000"/><w:sz w:val="24"/><w:szCs w:val="24"/></w:rPr>'
        '<w:fldChar w:fldCharType="separate"/></w:r>'
        '<w:r><w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:cs="Times New Roman"/>'
        '<w:color w:val="000000"/><w:sz w:val="24"/><w:szCs w:val="24"/></w:rPr>'
        "<w:t>1</w:t></w:r>"
        '<w:r><w:rPr><w:rFonts w:ascii="Times New Roman" w:hAnsi="Times New Roman" w:cs="Times New Roman"/>'
        '<w:color w:val="000000"/><w:sz w:val="24"/><w:szCs w:val="24"/></w:rPr>'
        '<w:fldChar w:fldCharType="end"/></w:r>'
        "</w:p>"
        "</w:ftr>"
    ).encode("utf-8")
    files[footer_name] = footer_xml

    # Register footer in [Content_Types].xml
    ct_key = "[Content_Types].xml"
    if ct_key in files:
        ct_root = ET.fromstring(files[ct_key])
        ct_ns = ct_root.tag.split("}")[0] + "}" if "}" in ct_root.tag else ""
        ET.register_namespace("", ct_ns.strip("{}"))
        has_override = any(
            el.get("PartName") == "/word/footer1.xml"
            for el in ct_root
            if el.tag.endswith("Override")
        )
        if not has_override:
            ET.SubElement(
                ct_root,
                f"{ct_ns}Override",
                {
                    "PartName": "/word/footer1.xml",
                    "ContentType": "application/vnd.openxmlformats-officedocument.wordprocessingml.footer+xml",
                },
            )
            files[ct_key] = ET.tostring(ct_root, encoding="utf-8", xml_declaration=True)

    # Register footer relationship in word/_rels/document.xml.rels
    rels_key = "word/_rels/document.xml.rels"
    footer_rid = None
    if rels_key in files:
        rels_root = ET.fromstring(files[rels_key])
        pkg_ns = rels_root.tag.split("}")[0] + "}" if "}" in rels_root.tag else ""
        ET.register_namespace("", pkg_ns.strip("{}"))
        max_id = 0
        for rel in rels_root:
            rid = rel.get("Id", "")
            m = re.fullmatch(r"rId(\d+)", rid)
            if m:
                max_id = max(max_id, int(m.group(1)))
            if rel.get("Target") == "footer1.xml":
                footer_rid = rid
        if footer_rid is None:
            footer_rid = f"rId{max_id + 1}"
            ET.SubElement(
                rels_root,
                f"{pkg_ns}Relationship",
                {
                    "Id": footer_rid,
                    "Type": "http://schemas.openxmlformats.org/officeDocument/2006/relationships/footer",
                    "Target": "footer1.xml",
                },
            )
            files[rels_key] = ET.tostring(rels_root, encoding="utf-8", xml_declaration=True)

    if footer_rid is None:
        return document_xml, files

    doc_root = ET.fromstring(document_xml)
    for sect_pr in doc_root.findall(f".//{w_ns}sectPr"):
        for existing in list(sect_pr.findall(f"{w_ns}footerReference")):
            if existing.get(f"{w_ns}type") == "default":
                sect_pr.remove(existing)
        fref = ET.Element(
            f"{w_ns}footerReference",
            {f"{w_ns}type": "default", f"{r_ns}id": footer_rid},
        )
        sect_pr.insert(0, fref)

    return ET.tostring(doc_root, encoding="utf-8", xml_declaration=True), files


def _style_manuscript_ajp(ms_root: ET.Element) -> None:
    """Format standalone Manuscript.docx body to match the attached AJP submission PDF."""
    w_ns = f"{{{NS['w']}}}"
    body = ms_root.find(f"{w_ns}body")
    if body is None:
        return

    def p_text(el: ET.Element) -> str:
        return "".join(t.text for t in el.findall(f".//{w_ns}t") if t.text).strip()

    def p_style(el: ET.Element) -> str | None:
        ps = el.find(f"./{w_ns}pPr/{w_ns}pStyle")
        return ps.get(f"{w_ns}val") if ps is not None else None

    def ensure_ppr(p: ET.Element) -> ET.Element:
        ppr = p.find(f"{w_ns}pPr")
        if ppr is None:
            ppr = ET.Element(f"{w_ns}pPr")
            p.insert(0, ppr)
        return ppr

    def set_align(p: ET.Element, jc_val: str) -> None:
        ppr = ensure_ppr(p)
        jc = ppr.find(f"{w_ns}jc")
        if jc is None:
            jc = ET.SubElement(ppr, f"{w_ns}jc")
        jc.set(f"{w_ns}val", jc_val)

    def add_page_break_before(p: ET.Element) -> None:
        ppr = ensure_ppr(p)
        if ppr.find(f"{w_ns}pageBreakBefore") is None:
            ET.SubElement(ppr, f"{w_ns}pageBreakBefore")

    def style_heading_runs(
        p: ET.Element,
        sz: int = 24,
        bold: bool = True,
        underline: bool = False,
        uppercase: bool = False,
    ) -> None:
        for r in p.findall(f".//{w_ns}r"):
            if uppercase:
                for t in r.findall(f"{w_ns}t"):
                    if t.text:
                        t.text = t.text.upper()
            rpr = r.find(f"{w_ns}rPr")
            if rpr is None:
                rpr = ET.Element(f"{w_ns}rPr")
                r.insert(0, rpr)
            for tag in ("rFonts", "sz", "szCs", "color", "b", "bCs", "u"):
                old = rpr.find(f"{w_ns}{tag}")
                if old is not None:
                    rpr.remove(old)
            ET.SubElement(
                rpr,
                f"{w_ns}rFonts",
                {
                    f"{w_ns}ascii": "Times New Roman",
                    f"{w_ns}hAnsi": "Times New Roman",
                    f"{w_ns}cs": "Times New Roman",
                },
            )
            ET.SubElement(rpr, f"{w_ns}color", {f"{w_ns}val": "000000"})
            ET.SubElement(rpr, f"{w_ns}sz", {f"{w_ns}val": str(sz)})
            ET.SubElement(rpr, f"{w_ns}szCs", {f"{w_ns}val": str(sz)})
            if bold:
                ET.SubElement(rpr, f"{w_ns}b")
                ET.SubElement(rpr, f"{w_ns}bCs")
            else:
                ET.SubElement(rpr, f"{w_ns}b", {f"{w_ns}val": "0"})
                ET.SubElement(rpr, f"{w_ns}bCs", {f"{w_ns}val": "0"})
            if underline:
                ET.SubElement(rpr, f"{w_ns}u", {f"{w_ns}val": "single"})

    def strip_heading_prefix(p: ET.Element) -> None:
        runs = [(r, r.find(f"{w_ns}t")) for r in p.findall(f"{w_ns}r")]
        runs = [(r, t) for r, t in runs if t is not None and t.text]
        if not runs:
            return
        full = "".join(t.text for _, t in runs)
        m = re.match(r"^\s*\d+(?:\.\d+)*\.?[\s\u00A0]+", full)
        if not m:
            return
        rem = len(m.group(0))
        for r, t in runs:
            if rem <= 0:
                break
            txt = t.text or ""
            if rem >= len(txt):
                rem -= len(txt)
                t.text = ""
            else:
                t.text = txt[rem:]
                rem = 0
        for r, t in runs:
            if (t.text or "") == "":
                p.remove(r)

    def make_divider_p(label: str, page_break: bool = True) -> ET.Element:
        p = ET.Element(f"{w_ns}p")
        ppr = ET.SubElement(p, f"{w_ns}pPr")
        if page_break:
            ET.SubElement(ppr, f"{w_ns}pageBreakBefore")
        ET.SubElement(ppr, f"{w_ns}jc", {f"{w_ns}val": "center"})
        ET.SubElement(
            ppr,
            f"{w_ns}spacing",
            {f"{w_ns}before": "0", f"{w_ns}after": "240", f"{w_ns}line": "480", f"{w_ns}lineRule": "auto"},
        )
        r = ET.SubElement(p, f"{w_ns}r")
        rpr = ET.SubElement(r, f"{w_ns}rPr")
        ET.SubElement(
            rpr,
            f"{w_ns}rFonts",
            {f"{w_ns}ascii": "Times New Roman", f"{w_ns}hAnsi": "Times New Roman", f"{w_ns}cs": "Times New Roman"},
        )
        ET.SubElement(rpr, f"{w_ns}color", {f"{w_ns}val": "000000"})
        ET.SubElement(rpr, f"{w_ns}b")
        ET.SubElement(rpr, f"{w_ns}bCs")
        ET.SubElement(rpr, f"{w_ns}u", {f"{w_ns}val": "single"})
        ET.SubElement(rpr, f"{w_ns}sz", {f"{w_ns}val": "32"})
        ET.SubElement(rpr, f"{w_ns}szCs", {f"{w_ns}val": "32"})
        t = ET.SubElement(r, f"{w_ns}t")
        t.text = label
        return p

    # 1. Remove Quarto book cover Title, TOC sdt, and duplicate chapter-1 title before Title Page
    children = list(body)
    title_page_idx = None
    for idx, el in enumerate(children):
        if el.tag == f"{w_ns}p" and p_style(el) in DOCX_HEADING1_STYLES:
            if _normalize_heading_text(p_text(el)) == "title page":
                title_page_idx = idx
                break
    if title_page_idx is not None:
        for el in children[:title_page_idx]:
            if el.tag in (f"{w_ns}p", f"{w_ns}sdt"):
                body.remove(el)

    # 2. Style headings, page breaks, right-aligned word counts, and Figures section
    in_title_page = False
    in_figures = False
    need_fig_break = False
    intro_el = None

    for el in list(body):
        if el.tag == f"{w_ns}tbl" and in_figures:
            if need_fig_break:
                first_p = el.find(f".//{w_ns}p")
                if first_p is not None:
                    add_page_break_before(first_p)
                need_fig_break = False
            # Bold "Figure X:" lead-in and left-align caption paragraphs inside figure table
            for p in el.findall(f".//{w_ns}p"):
                txt = p_text(p)
                if re.match(r"^Figure[\u00A0 ]+\d+:", txt):
                    set_align(p, "left")
                    style_caption_leadin(p, w_ns)
                    need_fig_break = True
            continue

        if el.tag != f"{w_ns}p":
            continue

        st = p_style(el)
        txt = p_text(el)
        norm = _normalize_heading_text(txt)

        if st in DOCX_HEADING_STYLE_IDS:
            strip_heading_prefix(el)
            txt = p_text(el)
            norm = _normalize_heading_text(txt)

            if st in DOCX_HEADING1_STYLES:
                in_title_page = norm == "title page"
                in_figures = norm == "figures"
                if norm == "title page":
                    set_align(el, "center")
                    style_heading_runs(el, sz=32, bold=True, underline=True)
                elif norm == "plain language summary":
                    add_page_break_before(el)
                    set_align(el, "center")
                    style_heading_runs(el, sz=24, bold=False, underline=False)
                elif norm == "abstract":
                    add_page_break_before(el)
                    set_align(el, "center")
                    style_heading_runs(el, sz=32, bold=True, underline=True)
                elif norm == "introduction":
                    intro_el = el
                    style_heading_runs(el, sz=24, bold=True, uppercase=True)
                elif norm in ("methods", "results", "discussion"):
                    style_heading_runs(el, sz=24, bold=True, uppercase=True)
                elif norm == "references":
                    add_page_break_before(el)
                    style_heading_runs(el, sz=24, bold=True, uppercase=True)
                elif norm == "figures":
                    add_page_break_before(el)
                    style_heading_runs(el, sz=24, bold=True, uppercase=False)
            else:
                style_heading_runs(el, sz=24, bold=True, uppercase=False)
            continue

        if in_title_page and any(
            txt.startswith(pfx)
            for pfx in (
                "Word count:",
                "Abstract:",
                "Main text:",
                "References:",
                "Number of tables and figures:",
            )
        ):
            set_align(el, "right")

        if in_figures:
            has_drawing = el.find(f".//{w_ns}drawing") is not None
            if has_drawing and need_fig_break:
                add_page_break_before(el)
                need_fig_break = False
            if re.match(r"^Figure[\u00A0 ]+\d+:", txt):
                set_align(el, "left")
                style_caption_leadin(el, w_ns)
                need_fig_break = True

    # 3. Insert centered, bold, underlined "Text" divider on new page right before INTRODUCTION
    if intro_el is not None:
        idx = list(body).index(intro_el)
        body.insert(idx, make_divider_p("Text", page_break=True))


def style_caption_leadin(p: ET.Element, w_ns: str) -> None:
    """Make the leading 'Figure N:' bold in a figure caption paragraph (handles multi-run captions)."""
    runs = list(p.findall(f"{w_ns}r"))
    if not runs:
        return
    full = "".join(
        (t.text or "") for r in runs for t in r.findall(f"{w_ns}t")
    )
    m = re.match(r"^(Figure[\u00A0 ]+\d+:)", full)
    if not m:
        return
    prefix_len = len(m.group(1))
    rem = prefix_len
    for r in list(runs):
        if rem <= 0:
            break
        t = r.find(f"{w_ns}t")
        if t is None or not t.text:
            continue
        txt = t.text
        if rem >= len(txt):
            rem -= len(txt)
            rpr = r.find(f"{w_ns}rPr")
            if rpr is None:
                rpr = ET.Element(f"{w_ns}rPr")
                r.insert(0, rpr)
            if rpr.find(f"{w_ns}b") is None:
                ET.SubElement(rpr, f"{w_ns}b")
                ET.SubElement(rpr, f"{w_ns}bCs")
        else:
            head = txt[:rem]
            tail = txt[rem:]
            rem = 0
            t.text = head
            rpr = r.find(f"{w_ns}rPr")
            if rpr is None:
                rpr = ET.Element(f"{w_ns}rPr")
                r.insert(0, rpr)
            if rpr.find(f"{w_ns}b") is None:
                ET.SubElement(rpr, f"{w_ns}b")
                ET.SubElement(rpr, f"{w_ns}bCs")
            if tail:
                new_r = ET.Element(f"{w_ns}r")
                new_t = ET.SubElement(new_r, f"{w_ns}t")
                new_t.set("{http://www.w3.org/XML/1998/namespace}space", "preserve")
                new_t.text = tail
                idx = list(p).index(r)
                p.insert(idx + 1, new_r)


def _split_manuscript_and_appendix(
    document_xml: bytes,
    other_files: dict[str, bytes],
    output_dir: Path,
    debug: bool = False,
) -> tuple[Path, Path] | None:
    """Split a combined book document.xml at the Appendix Heading1 boundary into Manuscript.docx and Appendix.docx."""
    w_ns = f"{{{NS['w']}}}"
    root = ET.fromstring(document_xml)
    body = root.find(f"{w_ns}body")
    if body is None:
        return None

    children = list(body)
    split_idx: int | None = None
    for idx, el in enumerate(children):
        if el.tag != f"{w_ns}p":
            continue
        pstyle = el.find(f"./{w_ns}pPr/{w_ns}pStyle")
        style_val = pstyle.get(f"{w_ns}val") if pstyle is not None else None
        text = "".join(t.text for t in el.findall(f".//{w_ns}t") if t.text).strip()
        if style_val in DOCX_HEADING1_STYLES and text.lower() == "appendix":
            split_idx = idx
            break

    if split_idx is None:
        return None

    sect_pr = children[-1] if children and children[-1].tag == f"{w_ns}sectPr" else None
    end_idx = len(children) - 1 if sect_pr is not None else len(children)

    # 1. Manuscript.docx: everything before the Appendix boundary + final sectPr, styled to match AJP PDF
    ms_root = copy.deepcopy(root)
    ms_body = ms_root.find(f"{w_ns}body")
    for el in list(ms_body):
        ms_body.remove(el)
    for el in children[:split_idx]:
        ms_body.append(copy.deepcopy(el))
    if sect_pr is not None:
        ms_body.append(copy.deepcopy(sect_pr))
    _style_manuscript_ajp(ms_root)

    ms_files = dict(other_files)
    if "word/styles.xml" in ms_files:
        ms_files["word/styles.xml"] = _apply_ajp_styles(ms_files["word/styles.xml"], is_manuscript=True)
    ms_xml, ms_files = _add_page_number_footer(
        ET.tostring(ms_root, encoding="utf-8", xml_declaration=True), ms_files
    )

    # 2. Appendix.docx: document Title + TOC (if present) + Appendix section + final sectPr
    app_root = copy.deepcopy(root)
    app_body = app_root.find(f"{w_ns}body")
    for el in list(app_body):
        app_body.remove(el)
    # Keep title paragraph and TOC sdt at the top of Appendix.docx if present
    for el in children[:2]:
        if el.tag == f"{w_ns}sdt":
            app_body.append(copy.deepcopy(el))
        elif el.tag == f"{w_ns}p":
            pstyle = el.find(f"./{w_ns}pPr/{w_ns}pStyle")
            if pstyle is not None and pstyle.get(f"{w_ns}val") == "Title":
                title_el = copy.deepcopy(el)
                t_nodes = title_el.findall(f".//{w_ns}t")
                if t_nodes:
                    t_nodes[-1].text = (t_nodes[-1].text or "") + " (Supplementary Appendix)"
                app_body.append(title_el)
    for el in children[split_idx:end_idx]:
        app_body.append(copy.deepcopy(el))
    if sect_pr is not None:
        app_body.append(copy.deepcopy(sect_pr))

    app_files = dict(other_files)
    if "word/styles.xml" in app_files:
        app_files["word/styles.xml"] = _apply_ajp_styles(app_files["word/styles.xml"], is_manuscript=False)
    app_xml, app_files = _add_page_number_footer(
        ET.tostring(app_root, encoding="utf-8", xml_declaration=True), app_files
    )

    ms_path = output_dir / "Manuscript.docx"
    app_path = output_dir / "Appendix.docx"
    _write_docx(ms_path, ms_xml, ms_files)
    _write_docx(app_path, app_xml, app_files)
    if debug:
        eprint(f"Wrote split files: {ms_path} and {app_path}")
    return ms_path, app_path


def patch_docx(input_path: Path, output_path: Path | None = None, debug: bool = False) -> int:
    if output_path is None:
        output_path = input_path

    if not input_path.exists() or input_path.suffix.lower() != ".docx":
        return 0
    if input_path.name in {"Manuscript.docx", "Appendix.docx"}:
        return 0

    with zipfile.ZipFile(input_path) as z:
        if "word/document.xml" not in z.namelist():
            return 0
        document_xml = z.read("word/document.xml")
        other_files = {name: z.read(name) for name in z.namelist() if name != "word/document.xml"}

    project_dir = Path.cwd()
    if input_path.parent.name == "_book":
        project_dir = input_path.parent.parent
    citation_scopes = _citation_scopes(project_dir)
    hyperlink_targets = _hyperlink_targets(other_files.get("word/_rels/document.xml.rels"))

    new_xml, patched = _patch_document_xml(
        document_xml,
        citation_scopes=citation_scopes,
        hyperlink_targets=hyperlink_targets,
        debug=debug,
    )

    styles_xml = other_files.get("word/styles.xml")
    numbering_xml = other_files.get("word/numbering.xml")
    if styles_xml:
        new_styles_xml, new_numbering_xml, style_patched = _strip_main_heading_numbering(
            styles_xml,
            numbering_xml,
            debug=debug,
        )
        other_files["word/styles.xml"] = new_styles_xml
        if new_numbering_xml is not None:
            other_files["word/numbering.xml"] = new_numbering_xml
        patched += style_patched

    new_settings_xml, settings_patched = _set_update_fields(other_files.get("word/settings.xml"))
    if new_settings_xml is not None:
        other_files["word/settings.xml"] = new_settings_xml
        patched += settings_patched

    # Write pruned combined docx and standalone Manuscript.docx + Appendix.docx
    _write_docx(output_path, new_xml, other_files)
    _split_manuscript_and_appendix(new_xml, other_files, output_path.parent, debug=debug)

    return patched


def main() -> int:
    args = [a for a in sys.argv[1:] if a != "--debug"]
    debug = "--debug" in sys.argv

    if len(args) == 0:
        targets = _read_quarto_output_files()
        if debug:
            eprint("Targets:", targets)
        total = 0
        for p in targets:
            if p.suffix.lower() != ".docx":
                continue
            total += patch_docx(p, debug=debug)
        if debug:
            eprint(f"Patched {total} paragraphs")
        return 0

    if len(args) not in (1, 2):
        eprint("Usage: patch_appendix_docx.py input.docx [output.docx] [--debug]")
        return 2

    inp = Path(args[0])
    out = Path(args[1]) if len(args) == 2 else None
    patched = patch_docx(inp, out, debug=debug)
    if debug:
        eprint(f"Patched {patched} paragraphs")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
