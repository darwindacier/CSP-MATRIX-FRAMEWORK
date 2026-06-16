# Memoria de cambios — 2026-06-16

Este archivo registra las tareas realizadas por el asistente Kimi Code CLI el día
`2026-06-16` sobre el repositorio **CSP-MATRIX-FRAMEWORK**.

---

## 1. Creación de `.gitignore`

**Archivo creado:** `.gitignore`

Se analizó la estructura del proyecto (Python + LaTeX + resultados numéricos) y se
generó un `.gitignore` que ignora:

- Bytecode y cachés de Python (`__pycache__/`, `*.pyc`, entornos virtuales, etc.).
- Archivos auxiliares de LaTeX (`*.aux`, `*.bbl`, `*.blg`, `*.log`, `*.out`,
  `*.synctex`, `*.toc`, etc.).
- Documentos generados (`*.pdf`, `*.png`, `*.jpg`, etc.).
- Datos y resultados reproducibles (`*.csv`, `*.zip`).
- Configuración local de editores y metadatos del SO (`.claude/`, `.vscode/`,
  `.idea/`, `.DS_Store`, `Thumbs.db`).

**Verificación:** se comprobó con `git check-ignore` que los archivos generados
existentes (`__pycache__/`, `article_matrix.pdf`, `fig_*.png`, `*.csv`, `.zip`,
`.claude/settings.local.json`) quedan ignorados, y que ningún archivo actualmente
rastreado por Git se ignora por error.

---

## 2. Inserción del enlace al repositorio de GitHub

**Enlace proporcionado por el usuario:**
`https://github.com/darwindacier/CSP-MATRIX-FRAMEWORK`

Se reemplazó el placeholder `[REPOSITORY URL / DOI --- TO BE INSERTED]` en las
secciones de disponibilidad de datos/código de ambos artículos:

### 2.1 `article_matrix.tex`

- **Sección:** `Data and code availability` (línea 1434).
- **Texto resultante:**
  ```latex
  openly available in the public repository \url{https://github.com/darwindacier/CSP-MATRIX-FRAMEWORK}
  and are also provided as a supplementary material archive.
  ```

### 2.2 `IJPR_Submission/article_ijpr.tex`

- **Sección:** `Data availability statement` (línea 1413).
- **Texto resultante:**
  ```latex
  the public repository \url{https://github.com/darwindacier/CSP-MATRIX-FRAMEWORK}.
  ```

---

## 3. Compilación de los documentos LaTeX

Se utilizó **MiKTeX 21.6.28** (`pdflatex.exe` ubicado en
`C:\Users\DARWIN\AppData\Local\Programs\MiKTeX 2.9\miktex\bin\x64\`).

Cada documento se compiló **dos veces** para resolver referencias cruzadas.

| Documento | Resultado | Páginas | Tamaño del PDF | Observaciones |
|---|---|---|---|---|
| `article_matrix.tex` | ✅ Éxito (exit code 0) | 24 | ~1.27 MB | Segunda pasada sin advertencias de referencias |
| `IJPR_Submission/article_ijpr.tex` | ✅ Éxito (exit code 0) | 37 | ~1.28 MB | Segunda pasada sin advertencias de referencias |

**Verificación post-compilación:**
Se confirmó mediante `Select-String` que la cadena
`github.com/darwindacier/CSP-MATRIX-FRAMEWORK` aparece dentro de ambos PDFs
generados.

**Advertencias persistentes:**
Ambas compilaciones arrojan advertencias preexistentes de `hyperref` del tipo
*“destination with the same identifier (name{table.X}) has been already used”*.
Estas no impiden la generación del PDF ni la visualización del enlace; provienen
de contadores de entornos numerados que compiten con `table`/`figure`. No se
modificaron porque escapan al alcance de la tarea solicitada.

---

## 4. Archivos modificados o creados

- **Creado:** `.gitignore`
- **Creado:** `MEMORY.md` (este archivo)
- **Modificado:** `article_matrix.tex`
- **Modificado:** `IJPR_Submission/article_ijpr.tex`
- **Generados (ya ignorados por `.gitignore`):** `article_matrix.pdf`,
  `article_matrix.aux`, `article_matrix.log`, `article_matrix.out`, y sus
  equivalentes en `IJPR_Submission/`.
