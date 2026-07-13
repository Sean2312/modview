import polars as pl
from pathlib import Path
from dataclasses import dataclass
from modview.reader.base_reader import BaseReader
from modview.core.models import BedFile
from modview.config.modkit_bedmethyl import ModkitBedMethyl

@dataclass
class BedReader(BaseReader):

    def valid_extensions(self) -> list[str]:
        return [".bed"]
    
    def _validate_file(self, path: Path) -> tuple[str, bool]:
        if not path.exists():
            return False, "File does not exist"
        if not path.is_file():
            return False, "Path is not a file"
        if path.suffix.lower() not in self.valid_extensions():
            return False, f"Invalid extension {path.suffix}"
        return True, ""
    
    def _load_single_file(
            self,
            path: Path,
            condition: str,
            sep: str
        ) -> dict[str, bool | str]:

        is_valid, error = self._validate_file(path)
        if not is_valid:
            return {"success": False, "error": error}
        
        try: 
            df = pl.scan_csv(
                path,
                separator=sep,
                has_header=False,
                comment_prefix="#",
                new_columns=ModkitBedMethyl.INITIAL_COLS
            ).select(ModkitBedMethyl.REDUCED_COLS)

            return {
                "success" : True,
                "name": path.name,
                "file": BedFile(name=path.stem, dataframe=df, condition=condition)
            }
        except pl.exceptions.PolarsError as e:
            return {"success": False, "error": f"Polars error: {e}"}
        except Exception as e: 
            return {"success": False, "error": f"Unexpected error: {e}"}