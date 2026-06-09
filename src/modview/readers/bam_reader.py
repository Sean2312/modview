from dataclasses import dataclass
from pathlib import Path
import pysam
from modview.readers.base_reader import BaseReader
from modview.core.models import BamFile

@dataclass
class BamReader(BaseReader):

    @property
    def valid_extensions(self) -> list[str]:
        return [".bam"]
    
    #TODO: Could be added to BaseReader since its redundant code
    def _validate_file(
        self,
        path: str | Path
    ) -> tuple[str, bool]:
        if not path.exists():
            return False, "File does not exist"
        if not path.is_file():
            return False, "Path is not a file"
        if path.suffix.lower() not in self.valid_extensions:
            return False, f"Invalid extension {path.suffix}"
        return True, ""
    
    def _load_single_file(
        self, 
        path: str | Path,
        condition: str, 
        sep: str 
    ) -> dict[str, bool | str]:
        _ = sep # Unused
        is_valid, error = self._validate_file(path)
        if not is_valid:
            return {"success": False, "error": error}
        try:
            samfile = pysam.AlignmentFile(path, "rb")
            return {
                "success": True,
                "name": path.name,
                "file": BamFile(name=path.stem, file=path ,bam=samfile, condition=condition)
            }
        except Exception as e: 
            return {"success": False, "error": f"Unexpected error: {e}"}