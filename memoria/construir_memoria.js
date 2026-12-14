// construir_memoria.js (2026-12-13): memoria_bloques.json -> memoria_TFM.docx con el formato de la guía del TFM
// (Times New Roman 12, interlineado 1,5, justificado, 6 pt antes y 0 después). Uso: node construir_memoria.js
const fs = require('fs');
const d = require('docx');
const { Document, Packer, Paragraph, TextRun, HeadingLevel, AlignmentType, TableOfContents, PageBreak, Footer, PageNumber, LevelFormat, Table, TableRow, TableCell, WidthType, BorderStyle, ShadingType, ImageRun } = d;
const J = JSON.parse(fs.readFileSync('memoria_bloques.json', 'utf8'));
const F = 'Times New Roman';
// **negrita** y `código` dentro del texto; [COMPLETAR…] y [VERIFICAR…] en rojo para encontrarlos
function corridas(x) {
  const out = []; const re = /(\*\*[^*]+\*\*|`[^`]+`|\[(?:COMPLETAR|VERIFICAR)[^\]]*\])/g; let i = 0, m;
  while ((m = re.exec(x))) {
    if (m.index > i) out.push(new TextRun({ text: x.slice(i, m.index), font: F, size: 24 }));
    const s = m[0];
    if (s.startsWith('**')) out.push(new TextRun({ text: s.slice(2, -2), bold: true, font: F, size: 24 }));
    else if (s.startsWith('`')) out.push(new TextRun({ text: s.slice(1, -1), font: 'Courier New', size: 22 }));
    else out.push(new TextRun({ text: s, font: F, size: 24, color: 'C00000', highlight: 'yellow' }));
    i = m.index + s.length;
  }
  if (i < x.length) out.push(new TextRun({ text: x.slice(i), font: F, size: 24 }));
  return out;
}
const cuerpo = { line: 360, before: 120, after: 0 };
const hijos = [];
const [titulo, autor, linea3] = J.meta;
hijos.push(new Paragraph({ alignment: AlignmentType.CENTER, spacing: { before: 3000, after: 400 }, children: [new TextRun({ text: titulo, bold: true, font: F, size: 32 })] }));
hijos.push(new Paragraph({ alignment: AlignmentType.CENTER, spacing: { before: 600 }, children: [new TextRun({ text: autor, font: F, size: 28 })] }));
hijos.push(new Paragraph({ alignment: AlignmentType.CENTER, spacing: { before: 400 }, children: [new TextRun({ text: linea3, font: F, size: 24 })] }));
hijos.push(new Paragraph({ alignment: AlignmentType.CENTER, spacing: { before: 400 }, children: [new TextRun({ text: 'Código: https://github.com/joaquinezequiel7jp-svg/TFM_LUAD', font: F, size: 24 })] }));
hijos.push(new Paragraph({ children: [new PageBreak()] }));
hijos.push(new Paragraph({ heading: HeadingLevel.HEADING_1, children: [new TextRun({ text: 'Índice', font: F })] }));
hijos.push(new TableOfContents('Índice', { hyperlink: true, headingStyleRange: '1-2' }));
hijos.push(new Paragraph({ children: [new PageBreak()] }));
hijos.push(new Paragraph({ heading: HeadingLevel.HEADING_1, children: [new TextRun({ text: 'Lista de tablas y figuras', font: F })] }));
// 14/12: lista armada desde las leyendas (texto hasta la primera referencia entre corchetes o el primer punto y coma)
for (const b of J.bloques.filter(b => b.t === 'leyenda')) {
  const m = b.x.match(/^((?:Tabla|Figura) [A-Z]?\d+\. [^.;\[]*)/), t = (m ? m[1] : b.x).trim().replace(/[.,]$/, '');
  hijos.push(new Paragraph({ spacing: { line: 276, before: 60, after: 0 }, children: [new TextRun({ text: t, font: F, size: 22 })] }));
}
hijos.push(new Paragraph({ children: [new PageBreak()] }));
let primero = true;
for (const b of J.bloques) {
  if (b.t === 'h1') { if (!primero) hijos.push(new Paragraph({ children: [new PageBreak()] })); primero = false;
    hijos.push(new Paragraph({ heading: HeadingLevel.HEADING_1, children: [new TextRun({ text: b.x, font: F })] })); }
  else if (b.t === 'h2') hijos.push(new Paragraph({ heading: HeadingLevel.HEADING_2, children: [new TextRun({ text: b.x, font: F })] }));
  else if (b.t === 'h3') hijos.push(new Paragraph({ heading: HeadingLevel.HEADING_3, children: [new TextRun({ text: b.x, font: F })] }));
  else if (b.t === 'li') hijos.push(new Paragraph({ numbering: { reference: 'vinetas', level: 0 }, alignment: AlignmentType.JUSTIFIED, spacing: cuerpo, children: corridas(b.x) }));
  else if (b.t === 'ol') hijos.push(new Paragraph({ numbering: { reference: 'numeros', level: 0 }, alignment: AlignmentType.JUSTIFIED, spacing: cuerpo, children: corridas(b.x) }));
  else if (b.t === 'img') {   // 14/12: figuras PNG, ancho máximo del texto (6,25 pulgadas a 96 px por pulgada)
    const buf = fs.readFileSync(b.src), w = buf.readUInt32BE(16), h = buf.readUInt32BE(20), W = 600;
    hijos.push(new Paragraph({ alignment: AlignmentType.CENTER, keepNext: true, spacing: { before: 240, after: 60 }, children: [new ImageRun({ type: 'png', data: buf, transformation: { width: W, height: Math.round(h * W / w) } })] }));
  }
  else if (b.t === 'leyenda') hijos.push(new Paragraph({ alignment: AlignmentType.LEFT, spacing: { line: 276, before: 240, after: 60 }, keepNext: true, children: corridas(b.x).map(r => r) }));
  else if (b.t === 'tabla') {
    const nc = b.filas[0].length, ancho = 9071, w = Math.floor(ancho / nc), anchos = Array(nc).fill(w); anchos[nc - 1] = ancho - w * (nc - 1);
    const borde = { style: BorderStyle.SINGLE, size: 4, color: '808080' }, bordes = { top: borde, bottom: borde, left: borde, right: borde };
    hijos.push(new Table({ width: { size: ancho, type: WidthType.DXA }, columnWidths: anchos,
      rows: b.filas.map((f, i) => new TableRow({ tableHeader: i === 0, children: f.map((c, k) => new TableCell({ borders: bordes, width: { size: anchos[k], type: WidthType.DXA },
        shading: i === 0 ? { fill: 'E7E6E6', type: ShadingType.CLEAR, color: 'auto' } : undefined, margins: { top: 40, bottom: 40, left: 60, right: 60 },
        children: [new Paragraph({ alignment: AlignmentType.LEFT, spacing: { line: 240, before: 0, after: 0 }, children: [new TextRun({ text: c, font: F, size: 18, bold: i === 0 })] })] })) })) }));
  }
  else if (b.t === 'ref') hijos.push(new Paragraph({ alignment: AlignmentType.LEFT, spacing: { line: 276, before: 80, after: 0 }, indent: { left: 567, hanging: 567 }, children: [new TextRun({ text: b.x, font: F, size: 22 })] }));
  else hijos.push(new Paragraph({ alignment: AlignmentType.JUSTIFIED, spacing: cuerpo, children: corridas(b.x) }));
}
const doc = new Document({
  styles: {
    default: { document: { run: { font: F, size: 24 } } },
    paragraphStyles: [
      { id: 'Heading1', name: 'Heading 1', basedOn: 'Normal', next: 'Normal', quickFormat: true, run: { font: F, size: 32, bold: true }, paragraph: { spacing: { before: 240, after: 240 }, keepNext: true, outlineLevel: 0 } },
      { id: 'Heading2', name: 'Heading 2', basedOn: 'Normal', next: 'Normal', quickFormat: true, run: { font: F, size: 26, bold: true }, paragraph: { spacing: { before: 240, after: 120 }, keepNext: true, outlineLevel: 1 } },
      { id: 'Heading3', name: 'Heading 3', basedOn: 'Normal', next: 'Normal', quickFormat: true, run: { font: F, size: 24, bold: true, italics: true }, paragraph: { spacing: { before: 180, after: 60 }, keepNext: true, outlineLevel: 2 } },
    ],
  },
  numbering: { config: [
    { reference: 'vinetas', levels: [{ level: 0, format: LevelFormat.BULLET, text: '•', alignment: AlignmentType.LEFT, style: { paragraph: { indent: { left: 567, hanging: 283 } } } }] },
    { reference: 'numeros', levels: [{ level: 0, format: LevelFormat.DECIMAL, text: '%1.', alignment: AlignmentType.LEFT, style: { paragraph: { indent: { left: 567, hanging: 283 } } } }] },
  ] },
  sections: [{ properties: { page: { size: { width: 11906, height: 16838 }, margin: { top: 1418, bottom: 1418, left: 1701, right: 1418 } } },
    footers: { default: new Footer({ children: [new Paragraph({ alignment: AlignmentType.CENTER, children: [new TextRun({ children: [PageNumber.CURRENT], font: F, size: 20 })] })] }) },
    children: hijos }],
});
Packer.toBuffer(doc).then(b => { fs.writeFileSync('memoria_TFM.docx', b); console.log('memoria_TFM.docx escrito'); });
