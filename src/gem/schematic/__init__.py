"""KiCad schematic documents that GEM can edit (spec §21). No Qt in this package."""
from .document import Document, EditError

__all__ = ["Document", "EditError"]
