from abc import ABC, abstractmethod
from pathlib import Path
from typing import Any

class BaseReader(ABC):
    @staticmethod
    def detect_filetype(files_by_condition: dict[str, list[str | Path]]) -> str:
        suffixes = set()
        for files in files_by_condition.values():
            for file in files:
                path = Path(file)

                suffix = path.suffix.lower()

                if suffix == ".bai":
                    suffix = ".bam"

                if suffix not in {".bed", ".bam"}:
                    raise ValueError(
                        f"Unsupported file type: {path}"
                    )
                suffixes.add(suffix)

        if not suffixes:
            raise ValueError("No files provided")

        if len(suffixes) > 1:
            raise ValueError(
                f"Mixed file types: "
                f"{', '.join(sorted(suffixes))}"
            )

        return suffixes.pop()
    
    def load(self, files_by_condition: dict[str, list[str | Path]], sep: str = "\t") -> dict[str, Any]:
        if not files_by_condition:
            raise ValueError("No files provided. Expected non-empty dictionary")

        loaded, failed = {}, []

        for condition, paths in files_by_condition.items():
            if not isinstance(paths, (list, tuple)):
                raise ValueError(f"Expected list for condition: '{condition}'")
            
            for path in paths:
                result = self._load_single_file(Path(path), condition, sep)
                if result["success"]:
                    loaded[result["name"]] = result["file"]
                else: 
                    failed.append((path, result["error"]))
        
        self._handle_results(loaded, failed, files_by_condition)
        return loaded
    
    def _handle_results(self, loaded, failed, files_by_condition) -> None:
        if failed:
            summary = "\n".join(f"x {p}: {e}" for p, e in failed)
            print(f"WARNING: {len(failed)} file(s) failed:\n{summary}")
            if not loaded: 
                raise ValueError("All files failed to load")
        
        total = sum(len(p) for p in files_by_condition.values())
        print(f"Loaded {len(loaded)}/{total} files across {len(files_by_condition)} conditions")
    
    @abstractmethod
    def _validate_file(self, path: Path) -> tuple[str, bool]:
        ...
    
    @abstractmethod
    def _load_single_file(self, path: Path, condition: str, sep: str) -> dict[str, bool | str]:
        ...

    @property
    @abstractmethod
    def valid_extensions(self) -> list[str]:
        ...
