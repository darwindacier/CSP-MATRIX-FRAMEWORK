# Paquete de envío — International Journal of Production Research (IJPR)

> ⚠️ **PLAN B — NO ENVIAR mientras el paper 6 esté bajo revisión en EJOR.**
> Enviar a IJPR ahora = doble envío. Usar este paquete **solo** cuando EJOR haya
> rechazado el manuscrito o lo hayas **retirado formalmente**.

## Qué es esto
Versión del paper 6 ("A Matrix-Analytic Framework for the Economic Design of
CSP-k") reformateada para IJPR (Taylor & Francis), partiendo de la fuente EJOR
(`../article_matrix.tex`, estado tras Fase 4). La versión que está en EJOR **no
se tocó**.

## Cambios respecto a la versión EJOR (alineados con IJPR.txt, act. 2 jun 2026)
- **Clase y espaciado:** `article` 12pt, `\doublespacing` (T&F pide doble espacio
  para revisión).
- **Citas:** `natbib` cambiado de modo numérico `[numbers]` a **autor-año**
  (`[authoryear]`), que es el estilo Chicago author-date que usa IJPR. Los
  `\bibitem[Autor(año)]{clave}` ya estaban en formato autor-año, así que todas
  las citas resuelven sin tocar la bibliografía.
- **Abstract:** de estructurado estilo Emerald a **un solo párrafo sin
  estructura, 188 palabras** (límite IJPR = **200**).
- **Keywords:** 6, en minúscula, separadas por `;` (IJPR pide 5–6; al menos una
  debe elegirse de la lista de clasificación del portal al enviar).
- **MSC 2020:** eliminado (IJPR no lo usa).
- **Disclosure statement:** reescrito a la fórmula sugerida por IJPR; autor único.
- **Declaración de uso de IA generativa:** añadida (OBLIGATORIA en IJPR).
- **Author contributions statement:** CRediT + cláusula de *accountability* que
  pide IJPR.
- **Data availability statement:** convertido a DAS propio con placeholder de DOI.
- **references.bib:** añadido (IJPR exige `.bib` en envíos LaTeX); refleja las 18
  entradas, todos los DOIs verificados en Crossref.

## Cumplimiento de límites IJPR (Research Article)
| Requisito | Límite | Este paquete |
|---|---|---|
| Palabras (incl. abstract, tablas, refs, captions) | ≤ 12.000 | ~6.500 ✅ |
| Abstract sin estructura | ≤ 200 | 188 ✅ |
| Figuras + tablas combinadas | ≤ 15 | 13 ✅ |
| Keywords | 5–6 | 6 ✅ |
| Idioma | solo inglés | ✅ |

## Contenido del paquete
- `article_ijpr.tex` — manuscrito IJPR (compila a 31 pp, doble espacio).
- `article_ijpr.pdf` — PDF compilado.
- `fig_state_graph.png`, `fig_time_vs_i.png`, `fig_etc_heatmap.png`,
  `fig_sensitivity.png` — figuras.
- `cover_letter_IJPR.md` — carta de presentación (plantilla con advertencia).

## Compilación
```
pdflatex article_ijpr.tex
pdflatex article_ijpr.tex   # 2ª pasada para refs/citas
```
Última compilación: 31 pp, 0 referencias indefinidas, 0 warnings de citación.

## Pendiente del AUTOR antes de enviar (cuando EJOR libere el paper)
1. **Esperar a que EJOR rechace/retires** — no enviar antes (dual submission).
2. Borrar las advertencias ⚠️ de la carta y de este README.
3. Resolver los `% TODO (author)` del `.tex`:
   - **Declaración de IA generativa:** confirmar/ajustar para que refleje con
     veracidad tu propio uso de herramientas de IA.
   - **DAS:** insertar el DOI real de Zenodo/GitHub una vez depositado el repo.
4. Comprobar afiliación/email vigentes; añadir **ORCiD** (recomendado por IJPR).
5. **Single-blind:** IJPR usa revisión simple ciego → no hace falta anonimizar
   (pero al subir hay que cargar PDF "with author details" + el zip de fuentes
   LaTeX marcado como "LaTeX Source Files").
6. (Opcional, en revisión) migrar a la plantilla oficial `interact.cls` + estilo
   APA de T&F — no instalada en este equipo; para *primer envío* T&F acepta
   formato libre, así que no es bloqueante.
7. Diferenciar explícitamente del paper 5 (comparación multi-plan CSP-1/2/3) si
   ambos quedan en revisión, para evitar señales de solape.

## Recomendación de CONTENIDO (no bloqueante, sube probabilidad en IJPR)
IJPR exige como elementos "mandatory": (a) análisis exhaustivo de publicaciones
de *Production Research*, (b) modelo de ayuda a la decisión, (c) comparación con
el estado del arte, (d) **aplicaciones reales en sistemas de producción/
logística**, (e) *managerial insights*, (f) perspectivas de investigación. El
paper cubre b, c, e, f. Conviene reforzar (a) citando algún artículo reciente de
IJPR sobre inspección/calidad, y (d) ampliando el párrafo de aplicación
industrial (defensa, automotriz, farmacéutica). Hacerlo si EJOR rechaza y se
decide pivotar a IJPR.
