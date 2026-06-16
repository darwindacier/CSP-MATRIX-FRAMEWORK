# Paper 4 — Framework Matricial Unificado para CSP-k

> Demostrar que CSP-1, CSP-2, CSP-3 y cualquier CSP-k son casos particulares de una
> sola cadena de Markov con estructura de bloques (QBD finito), resoluble
> matricialmente sin derivar ecuaciones caso por caso.
> Plan completo: `../02_CSP_Economic_Design/PLAN_PAPER_2.md`, secciones 17–19.

## Estado actual

| Componente | Archivo | Estado |
|---|---|---|
| Framework matricial + solver estacionario + simulador + auto-test | `csp_matrix_framework.py` | ✅ Listo y validado |

Ejecutar: `python csp_matrix_framework.py` (auto-test completo, ~5–10 s).

## Diseño del modelo (`csp_matrix_framework.py`)

Para clearance `i` la cadena a nivel-unidad es **finita**:
- `S_0..S_{i-1}` — screening 100% con j conformes consecutivos
- `M` — muestreo fraccional (inspección con prob. f)
- `V_1..V_k` — verificación 100% de la j-ésima unidad tras un defecto en muestreo

`build_transition_matrix(i, f, p, k)` arma la matriz P (bloques por el contador de
screening); `CSPMatrixModel` resuelve `πP=π` por espacio nulo y calcula AFI, AOQ,
N_trans y el costo de 4 componentes.

**Decisión metodológica:** para `i` finito el solve directo del espacio nulo es
**exacto y más simple** que el método R-matrix de Neuts (que es para espacios
infinitos). El plan menciona Neuts; en la práctica el framework finito basta y se
puede presentar la estructura de bloques como el QBD subyacente.

## Validaciones que ya pasan (auto-test)

1. **CSP-1 (k=0)** vs Dodge: coinciden a 8 decimales.
2. **CSP-1/2/3** vs formas cerradas regenerativas (Papers 1/3): 8 decimales.
3. **CSP-4 (k=3), SIN forma cerrada**, vs Monte Carlo: <1% — *demuestra la generalidad*.
4. **N_trans** matricial = Q/L (forma cerrada CSP-1): exacto.

## Argumento de venta (lo que hace publicable al Paper 4)

El punto 3 es la contribución central: el framework optimiza planes para los que
**nadie derivó forma cerrada** (CSP-4, CSP-5, o planes híbridos no estándar). Unifica
la familia entera bajo un solo algoritmo matricial.

## Próximos pasos (memoria, §18–19)

- [ ] Generalizar a `k` arbitrario y a planes híbridos no estándar (ej. "3 unidades
      de verificación, solo la 3ª decide").
- [ ] Optimización en `(i, f, k)`: grid en `(i,k)` + Brent en `f` sobre el modelo matricial.
- [ ] Comparar tiempos/exactitud del solve matricial vs formas cerradas (cuando existen).
- [ ] (Opcional) extensión a inspección imperfecta (reemplazar p,q por p_obs,q_obs del Paper 2).
- [ ] Redacción `article_matrix.tex` (target EJOR / OR / J. Applied Probability).

## ⚠️ Notas

- Hereda el mismo **caveat de definiciones CSP-2/CSP-3** del Paper 3 (reglas de
  k-verificación de la memoria, no MIL-STD-1235). Reconciliar antes de enviar.
- Para `i` grande (cientos) el solve denso del espacio nulo es O(n³); para un
  optimizador pesado conviene un solver disperso o reutilizar las formas cerradas
  donde existan. El framework es para generalidad y validación, no para velocidad bruta.
- Paper 4 es la apuesta más teórica (tesis/posgrado según la memoria); Papers 2 y 3
  tienen prioridad.
