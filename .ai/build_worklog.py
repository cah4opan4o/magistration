"""Сборка журнала Word из заголовков и абзацев WORKLOG.md."""
from io import BytesIO
from pathlib import Path
from tempfile import NamedTemporaryFile

from docx import Document
from docx.shared import Cm, Pt, RGBColor


def build():
    folder = Path(__file__).resolve().parent
    source = folder / "WORKLOG.md"
    target = folder.parent / "отчёт" / "Журнал_работы.docx"
    doc = Document()
    section = doc.sections[0]
    section.page_width, section.page_height = Cm(21), Cm(29.7)
    section.left_margin = section.right_margin = Cm(2.4)
    section.top_margin = section.bottom_margin = Cm(2.5)
    for name, size, color in [
        ("Normal", 12, "203449"), ("Title", 24, "15334D"),
        ("Heading 1", 17, "096860"), ("Heading 2", 14, "15334D"),
    ]:
        font = doc.styles[name].font
        font.name, font.size = "Calibri", Pt(size)
        font.color.rgb = RGBColor.from_string(color)
    doc.styles["Normal"].paragraph_format.line_spacing = 1.15
    header = section.header.paragraphs[0].add_run("OFDM    /    ИССЛЕДОВАНИЕ ПРИЁМНИКА")
    header.font.size = Pt(9)
    header.font.color.rgb = RGBColor.from_string("096860")
    text = source.read_text(encoding="utf-8").strip()
    expected = []
    for block in text.split("\n\n"):
        line = " ".join(block.strip().splitlines())
        if not line:
            continue
        for prefix, style in [("### ", "Heading 2"), ("## ", "Heading 1"), ("# ", "Title")]:
            if line.startswith(prefix):
                line = line[len(prefix):]
                break
        else:
            style = "Normal"
        paragraph = doc.add_paragraph(line, style)
        if style == "Heading 1" and any(p.style.name == "Heading 1" for p in doc.paragraphs[:-1]):
            paragraph.paragraph_format.page_break_before = True
        expected.append(line)
    if not expected or not any(p.style.name == "Heading 1" for p in doc.paragraphs):
        raise ValueError("Нет записей журнала")
    buffer = BytesIO()
    doc.save(buffer)
    if [p.text for p in Document(buffer).paragraphs] != expected:
        raise ValueError("Текст Word расходится с журналом")
    with NamedTemporaryFile(dir=target.parent, suffix=".docx", delete=False) as tmp:
        tmp.write(buffer.getvalue())
    Path(tmp.name).replace(target)
    print(target.name)


if __name__ == "__main__":
    build()
