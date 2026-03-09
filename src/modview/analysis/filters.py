import polars as pl
from modview.REFACTORING.core.models import BedFile

class BedFilter:
    def __init__(self, min_coverage: int = None, min_modification_frequency: float = None):
        self.min_coverage = min_coverage
        self.min_modification_frequency = min_modification_frequency
        self.validate()

    def validate(self) -> None:
        if not self.min_coverage and not self.min_modification_frequency:
            raise ValueError(f"At least one filter value must be provided")
        if self.min_coverage is not None and self.min_coverage <= 0:
            raise ValueError(f"Coverage must be non negative")
        if self.min_modification_frequency is not None and not 0 <= self.min_modification_frequency <= 100:
            raise ValueError(f"Modification frequency must be between 0 and 100")
    
    def built_expression(self) -> list[pl.Expr]:
        expr = []
        if self.min_coverage is not None: 
            expr.append(pl.col("Score") >= self.min_coverage)
        if self.min_modification_frequency is not None:
            expr.append(pl.col("Percent_Modified") >= self.min_modification_frequency)
        return expr

    def apply(self, samples: dict[str, BedFile]) -> dict[str, BedFile]:
        if not samples:
            raise ValueError(f"No samples loaded")
        filter_expr = self.built_expression()

        expr = filter_expr[0] if len(filter_expr) == 1 else filter_expr[0] & filter_expr[1]
        for bedfile in samples.values():
            bedfile.dataframe = bedfile.dataframe.filter(expr)
        print(f"Filtered BedFile:\n"
              f"Coverage > {self.min_coverage}\n"
              f"Modificaton Freuquency > {self.min_modification_frequency}") 
        return samples
            