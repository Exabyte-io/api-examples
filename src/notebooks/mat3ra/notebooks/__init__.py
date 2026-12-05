import re
from collections import Counter
from pathlib import Path
from typing import Dict, List, Tuple

from . import db

# The notebooks and Markdown files as JupyterLite serves them, written by build_content.py.
CONTENT_PATH = Path(__file__).parent / "content"
HEADING_PATTERN = re.compile(r"^#+ +(.+)$", re.MULTILINE)


def read_files(content_path: Path) -> Dict[str, str]:
    """
    Returns the text of every Markdown file in content_path, by its path there.
    """
    return {
        path.relative_to(content_path).as_posix(): path.read_text(encoding="utf-8")
        for path in sorted(content_path.rglob("*.md"))
    }


TEXT_BY_PATH = read_files(CONTENT_PATH)
SEARCH_TABLE = db.create_search_table(TEXT_BY_PATH)


def get_title(text: str) -> str:
    """
    Returns the text of the first Markdown heading in text, or "" when it has none.
    """
    heading = HEADING_PATTERN.search(text)
    return heading.group(1).strip() if heading else ""


def find_files(query: str) -> List[Tuple[str, str]]:
    """
    Returns the path and title of each file whose path or text holds any word of query, best match first.
    """
    return [(path, get_title(TEXT_BY_PATH[path])) for path in db.find_files(SEARCH_TABLE, query)]


def read_file(path: str) -> str:
    """
    Returns the text of the file at path.
    """
    return TEXT_BY_PATH[path]


def list_folder(path: str) -> List[str]:
    """
    Returns the folder's sub-folders with their file count, then its files.
    """
    prefix = f"{path}/" if path else ""
    relative_paths = [file_path[len(prefix) :] for file_path in TEXT_BY_PATH if file_path.startswith(prefix)]
    file_count_by_subfolder = Counter(
        relative_path.split("/")[0] for relative_path in relative_paths if "/" in relative_path
    )
    rows = [f"{prefix}{name}/ (files: {count})" for name, count in file_count_by_subfolder.items()]
    return rows + [prefix + relative_path for relative_path in relative_paths if "/" not in relative_path]
