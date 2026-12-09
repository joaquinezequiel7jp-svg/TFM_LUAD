# Conceptos explicados (apuntes de estudio del TFM)

Explicaciones surgidas durante el trabajo (noviembre de 2026). Sirven para estudiar y para redactar la Metodología y la Discusión sin exposiciones teóricas extensas (la guía del TFM no las quiere en la memoria).

---

## 1. Normalización entre muestras: mediana de los cocientes (DESeq2)

**Objetivo:** corregir dos efectos técnicos que hacen que los conteos de un mismo gen no sean comparables entre muestras:
- **Profundidad de secuenciación:** una muestra con el doble de lecturas tiene el doble de conteos en todos los genes.
- **Sesgo de composición:** si unos pocos genes ocupan muchas lecturas en una muestra (p. ej., los del surfactante, SFTPC, en el pulmón normal), los demás reciben menos lecturas aunque tengan la misma cantidad de moléculas ("dilución").

**Pasos:**
1. **Muestra de referencia virtual:** para cada gen, el **promedio geométrico** de sus conteos en todas las muestras.
   - Por qué geométrico: las diferencias de profundidad son multiplicativas; el promedio geométrico es el centro en escala multiplicativa (equivale a promediar los log). Ejemplo: conteos 10 y 1000 → promedio aritmético 505 (cocientes 1/50 y ≈2, asimétricos); geométrico 100 (cocientes 1/10 y 10, simétricos). Ninguna muestra domina la referencia.
   - Los genes con 0 en alguna muestra quedan excluidos (su promedio geométrico es 0).
2. **Cocientes:** en cada muestra, conteo de cada gen / su valor de referencia.
3. **Factor de tamaño de la muestra:** la **mediana** de esos cocientes (no "mediana de la muestra / mediana de la referencia").
4. **Conteo normalizado** = conteo / factor de tamaño.

**Interpretación (la idea central):**
- El cociente de un gen mezcla dos cosas: `cociente = (factor técnico de la muestra) × (cambio biológico propio del gen)`, donde el factor técnico es **profundidad × dilución por composición**.
- En los genes que **no cambian** (ni sobre ni subexpresados), el cambio biológico vale 1: su cociente muestra **solo el factor técnico**, el efecto "limpio".
- La dilución, aunque la **causan** los genes que cambian, **afecta por igual** a todos los que no cambian: para ellos es técnica.
- Como la **mayoría** de los genes no cambian, sus cocientes se amontonan alrededor del mismo valor; los que cambian quedan dispersos hacia arriba o abajo. La mediana cae en ese montón mayoritario (sea cual sea el gen que quede justo en el medio) y entonces **el factor de tamaño "absorbe" el efecto de profundidad × composición**, mientras el cambio propio de los genes diferenciales se conserva.
- **Supuesto:** la mayoría de los genes no cambian (menos de la mitad, y no todos en la misma dirección).
- **Sin sesgo de composición** (y sin genes que cambien mucho), todos los cocientes de una muestra darían el mismo número (salvo ruido de muestreo): el factor de profundidad. En ese caso, dividir por el total de lecturas (CPM) daría lo mismo. Si el factor de la mediana **no** coincide con el cociente de los totales, hay sesgo de composición; con los cocientes no se separa profundidad de dilución, ni hace falta: para comparar un gen entre muestras importa el factor combinado.

**Ejemplo (profundidad):** S2 secuenciada el doble; el gen C cambia de verdad.

| Gen | S1 | S2 | Referencia | S1/ref | S2/ref |
|---|---|---|---|---|---|
| A | 10 | 20 | 14,1 | 0,71 | 1,41 |
| B | 100 | 200 | 141,4 | 0,71 | 1,41 |
| C | 50 | 300 | 122,5 | 0,41 | 2,45 |
| D | 30 | 60 | 42,4 | 0,71 | 1,41 |

Factores: S1 = 0,71; S2 = 1,41. A normalizado: 14,1 y 14,1 (iguales). C: 70,7 y 212,8 (la diferencia real se conserva). La mediana ignora el cociente extremo de C.

**Ejemplo (composición, con el tejido del TFM):** misma profundidad (1000 lecturas); A–D tienen igual expresión real en las dos muestras.

| Gen | Normal | Tumor | Referencia | Normal/ref | Tumor/ref |
|---|---|---|---|---|---|
| SFTPC | 500 | 50 | 158,1 | 3,16 | 0,316 |
| A, B, C, D (c/u) | 125 | 237,5 | 172,3 | 0,726 | 1,378 |

- Con CPM: A parece 1,9 veces más alto en el tumor (falso).
- Con la mediana de los cocientes: factores 0,726 y 1,378 → A normalizado 172 y 172 (iguales); SFTPC 689 y 36 (conserva su diferencia de ~19 veces). Los totales eran iguales (razón 1) pero los factores difieren (razón 1,9): esa diferencia es la dilución.

**En la expresión diferencial los conteos no se dividen antes:** DESeq2 modela el conteo esperado como `μᵢⱼ = sⱼ × qᵢⱼ` (factor de tamaño × expresión real). Se normaliza **dentro del modelo** porque el binomial negativo está definido sobre conteos y el conteo crudo lleva información sobre la precisión (un "20 normalizado" que viene de 10 lecturas es menos preciso que uno que viene de 40). Ejemplo: conteo 10 con s = 0,5 y conteo 40 con s = 2 → q = 20 en ambas: no hay cambio. Los conteos ya divididos (`counts(dds, normalized = TRUE)`) se usan para gráficos y tablas.

---

## 2. Shrinkage de la dispersión (dentro de `DESeq()`, para la expresión diferencial)

**Qué es:** una forma de **estimar mejor** la dispersión α de cada gen (de la que sale la varianza: Var = μ + α·μ²). No transforma los datos; mejora un parámetro del modelo y, con él, los valores p del test de Wald.

**Pasos:**
1. Factores de tamaño.
2. **α propio de cada gen:** máxima verosimilitud del binomial negativo con el diseño (`~ paciente + condición`). Con pocas muestras es ruidoso.
3. **Tendencia entre genes:** curva `α(μ) = a₀ + a₁/μ` ajustada con todos los genes (como una regresión de α sobre 1/μ, iterativa y robusta). Los genes poco expresados tienen más dispersión; los muy expresados se acercan al piso a₀.
4. **Cuánto se alejan los genes de la curva** en general (descontando el ruido esperado por estimar con pocas muestras): indica cuánto confiar en la tendencia.
5. **Estimación final (bayesiana; la curva es el "a priori" y los datos del gen, la evidencia):** aproximadamente `log α_final ≈ w · log α_propia + (1 − w) · log α_tendencia`.
   - El peso w depende de los **grados de libertad** (muestras − parámetros) y de **cuánto se alejan los genes de la curva**: con pocos grados de libertad manda la tendencia; con muchos, el gen.
   - Ejemplo: α_propia = 0,5, α_tendencia = 0,1, w = 0,6 → α_final ≈ 0,26.
   - En Seo: 154 muestras − 78 parámetros (77 pacientes + condición) = 76 grados de libertad → w cerca de 1: el shrinkage mueve poco.
   - **Excepción:** si el α propio está muy por encima de la curva (> 2 desvíos), se conserva (gen variable de verdad; encogerlo daría falsos positivos).
6. Test de Wald con α final.

**Otro shrinkage, distinto:** `lfcShrink` reduce los log₂FC exagerados de genes con pocos conteos. Sirve para ordenar o graficar genes, no para el test.

---

## 3. VST (*variance stabilizing transformation*, `vst()`, para machine learning)

**Problema:** en los conteos, la varianza crece con la media. Muchos métodos (PCA, distancias, regresión logística, elastic net, random forest, WGCNA) suponen varianzas comparables entre genes; con conteos crudos dominarían los genes muy expresados solo por tener números grandes.

**Qué es:** una **transformación de los datos**: se aplica una **única función g a cada valor** de la matriz (el conteo normalizado de cada gen en cada muestra), sin importar de qué gen es. Lo que se homogeneiza es la variabilidad de cada gen entre muestras.

**Pasos de `vst()`:**
1. Factores de tamaño → conteos normalizados q = conteo / s.
2. **Tendencia de la dispersión (a₀ y a₁).** Es el mismo tipo de ajuste que el paso 3 del shrinkage (no usa los α encogidos). Con `blind = TRUE` se **vuelve a estimar** con diseño `~ 1` (sin tumor/normal) y un subconjunto de 1000 genes: a₀ y a₁ propios, independientes de la expresión diferencial y sin usar etiquetas. Con `blind = FALSE` reutilizaría la tendencia de `DESeq()`.
3. **Varianza esperada según la media** (la misma fórmula para todos los genes, con la tendencia y no con el α propio de cada gen): `v(u) = u + α(u)·u² = b·u + a₀·u²`, con b = 1 + a₁. Dos genes con la misma media reciben la misma varianza esperada.
4. **Derivación de g:**
   - **Método delta:** cerca de la media, `g(Q) ≈ g(μ) + g′(μ)·(Q − μ)`, así que `Var(g(Q)) ≈ g′(μ)² · v(μ)`. Donde g es empinada estira; donde es plana comprime.
   - **Pendiente necesaria:** para que Var(g(Q)) sea constante, `g′(μ) = 1/√v(μ)`: chica donde la varianza es grande.
   - **Integral:** `g(q) = ∫₀^q du / √(b·u + a₀·u²)`.
   - **Fórmula cerrada** (integral de tabla; DESeq2): `g(q) = log₂[ (1 + a₁ + 2a₀q + 2·√(a₀q·(1 + a₁ + a₀q))) / (4a₀) ]`. La escala es libre (multiplicar g por una constante mantiene la varianza constante); DESeq2 la elige para que en conteos altos g ≈ log₂(q).
5. **Regímenes:** conteos altos → g ≈ log₂(q) (domina a₀·μ², dispersión biológica); conteos bajos → g ≈ constante + algo·√q (domina el término de Poisson); g(0) = log₂(b / 4a₀), finito (no hace falta sumar 1).
6. Resultado: matriz genes × muestras en escala tipo log₂ (`assay(vsd)`).

**Ejemplo numérico** (a₀ = 0,05, a₁ = 1): g(0) = 3,32; g(5) = 4,32; g(9) = 4,64; g(5000) = 12,29 (= log₂ 5000).

**Ejemplo de homogeneización** (conteos y tendencia inventados):

| Gen | Conteos | log₂(x+1) | Desvío | VST | Desvío |
|---|---|---|---|---|---|
| Bajo | 2, 5, 9 | 1,58 · 2,58 · 3,32 | 0,87 | 3,96 · 4,32 · 4,64 | 0,34 |
| Medio | 50, 80, 120 | 5,67 · 6,34 · 6,92 | 0,62 | 6,10 · 6,63 · 7,12 | 0,51 |
| Alto | 5000, 8000, 11000 | 12,29 · 12,97 · 13,43 | 0,57 | 12,29 · 12,97 · 13,43 | 0,57 |

**Alternativa:** `rlog`, más lenta y basada explícitamente en shrinkage.

---

## 4. log₂(x+1) frente a la VST

- **log₂(x+1) también comprime**, y comprime **más los valores grandes**: de 1000 a 10 000 (×10) sube 3,3 unidades; de 0 a 3 sube 2. Convierte diferencias multiplicativas en aditivas ("el doble" suma 1 en cualquier nivel) y reduce la cola derecha.
- **Su problema:** con la regla g′ = 1/√Var,
  - si Var ∝ μ² (desvío proporcional a la media; conteos altos) → la transformación estabilizadora es el **log**;
  - si Var ∝ μ (Poisson; conteos bajos) → es la **raíz cuadrada** (2√μ).
- El log es la VST correcta para genes muy expresados, pero en los poco expresados **comprime demasiado poco**: el salto 0 → 3 pesa casi como 1000 → 4000, aunque sea casi puro azar. La VST combina ambos regímenes con la transición definida por a₀ y a₁ estimados de los datos.

---

## 5. Normalización por cuantiles (microarrays; parte de RMA; OMICAS 9)

- **Supuesto:** todas las muestras deberían tener **la misma distribución global**; cualquier diferencia es técnica.
- **Pasos:** ordenar cada muestra de menor a mayor; promediar cada fila (cada rango) entre muestras; asignar a cada gen el promedio de su rango y volver al orden original (empates: promedio de los rangos empatados).
- **Resultado:** todas las muestras con los mismos valores en distinto orden; se conserva el orden de los genes dentro de cada muestra y se pierde la escala original.
- **Por qué no en este TFM:** supuesto más fuerte que el de la mediana de los cocientes (toda la distribución igual, no solo la mayoría de los genes). En tumor vs. normal la distribución global puede diferir de verdad (sesgo de composición), y los cuantiles borrarían parte de esa diferencia. Funciona en microarrays (diferencias globales técnicas: escáner, hibridación). Rabby et al. (2025) usaron RMA porque sus datos eran de microarrays.

---

## 6. Mapa: qué problema resuelve cada técnica

| Problema | Técnica | Uso |
|---|---|---|
| Diferencias entre muestras (profundidad, composición) | CPM (total de lecturas) | Simple; no corrige composición |
| | **Mediana de los cocientes (DESeq2)** | **Este TFM** |
| | TMM (edgeR) | RNA-seq; misma idea |
| | Cuantiles (RMA) | Microarrays |
| Longitud del gen (comparar genes dentro de una muestra) | RPKM, FPKM, TPM | No hace falta para comparar un gen entre muestras |
| Escala y varianza | log₂(x+1) | Infla el ruido de conteos bajos |
| | **VST**, rlog | **Machine learning en este TFM** |
| Diferencias entre cohortes o lotes | **Centrado por cohorte (con los pares)**, ComBat | **Clasificador final en este TFM** |

**Shrinkage vs. VST:** el shrinkage mejora una **estimación** (la dispersión) dentro del test; la VST cambia los **datos** que reciben los algoritmos. Comparten la tendencia de la dispersión como insumo. Se usan los dos, en pasos distintos.

---

## 7. Recorrido en este TFM (en cada cohorte por separado)

```
Conteos crudos
 ├─ Filtro de baja expresión + genes comunes entre cohortes
 ├─► Expresión diferencial: DESeq2 (factores de tamaño dentro del modelo,
 │                          dispersión con shrinkage, test de Wald)
 └─► vst(blind = TRUE): factores de tamaño + estabilización de la varianza
      └─► Boruta, elastic net, WGCNA, clasificadores, PCA, covariables
           └─► Clasificador final y test: centrado por cohorte (con los pares)
                (versión secundaria: variables relativas a genes de referencia)
```

```r
dds <- DESeqDataSetFromMatrix(conteos, metadatos, design = ~ paciente + condicion)
dds <- DESeq(dds)                 # factores de tamaño + dispersión con shrinkage + Wald
res <- results(dds, lfcThreshold = 1)
vsd <- vst(dds, blind = TRUE)     # factores de tamaño + VST, sin usar el diseño
X   <- t(assay(vsd))              # muestras x genes, para el machine learning
```

- En la cohorte de test, VST propia con `blind = TRUE` (no supervisada; fuga leve, transductiva, a declarar). Alternativa: aplicar la tendencia de dispersión del entrenamiento.

---

## 8. AUC y métricas de clasificación

- El clasificador da un **puntaje** (probabilidad de tumor). El **umbral** (p. ej., p ≥ 0,5) lo convierte en decisión; se fija en el entrenamiento y se aplica igual al test.
- **Matriz de confusión** → sensibilidad (tumores detectados / tumores) y especificidad (normales bien clasificados / normales). Cambiar el umbral las mueve en direcciones opuestas.
- **Curva ROC:** recorrer todos los umbrales de mayor a menor; cada uno da un punto (tasa de falsos positivos = 1 − especificidad, tasa de verdaderos positivos = sensibilidad). La curva sube cuando aparece un tumor y se corre a la derecha cuando aparece un normal. Perfecto: sube derecho en x = 0 (AUC = 1); azar: la diagonal (AUC = 0,5). Figura de ejemplo: `documentacion/figuras/curva_ROC.png` (8 muestras, AUC = 0,875).
- **AUC** = área bajo la curva = probabilidad de que un tumor al azar tenga mayor puntaje que un normal al azar (conteo de pares tumor–normal; empates valen 0,5). Ejemplo: 14 de 16 pares → 0,875.
- **Propiedades:** no depende del umbral; solo depende del **orden** de los puntajes (sumar o multiplicar por un positivo no lo cambia); no depende de la proporción de clases.
- **Lo que no dice:** qué umbral usar; si las probabilidades están bien calibradas (para eso el **Brier**, promedio de (p − y)²); el valor predictivo positivo en la población (depende de la prevalencia).
- La sensibilidad y la especificidad usan la columna "decisión" (tras el umbral); el AUC usa directamente los puntajes.
- **Corrimientos y AUC:** restar el mismo número a todas las muestras del test no cambia el orden → en un modelo lineal (puntaje = Σ wᵢ·genᵢ) el AUC no cambia en absoluto; en random forest (reglas por escalones) cambia poco. Sensibilidad, especificidad y Brier sí cambian (las muestras se mueven respecto del umbral fijo).

---

## 9. Fuga de información (*data leakage*)

**Definición:** información de los datos de evaluación, o que no estaría disponible al predecir un caso real, se filtra al entrenamiento; la métrica deja de medir el rendimiento en datos nuevos (casi siempre sale optimista).

| Tipo | Qué pasa | Ejemplo |
|---|---|---|
| 1. El test participa en un paso que aprende | Selección de genes, normalización, balanceo o hiperparámetros calculados con el test | Elegir genes con todas las muestras y después validar (Ambroise y McLachlan) |
| 2. Entrenamiento y test no independientes | "Casi la misma muestra" en los dos lados | SMOTE antes de la validación cruzada; el mismo paciente en ambos lados |
| 3. Una variable codifica la clase indirectamente | El modelo aprende un atajo | "TCGA = tumor"; el ID del paciente |

- Los pasos que aprenden con etiquetas (selección de genes, elegir n/K/hiperparámetros, el umbral, el balanceo) **no son fuga en sí**: lo son si se hacen con datos de evaluación. Regla: **ajustar con el entrenamiento y solo aplicar al test**.
- **Grados:** fuga de etiquetas (grave; infla incluso con datos al azar) y fuga de variables sin etiquetas (leve, "transductiva"; p. ej., centrar o aplicar la VST al test con sus propios valores; aceptable si se declara y el escenario es realista).
- **Conocer la proporción de clases del test** (centrado con los pares, que garantiza 50/50) es una **fuga de etiquetas a nivel agregado** (*prior leakage*, débil): no revela la etiqueta de cada muestra, pero ubica el promedio justo en el medio. No afecta el AUC (solo orden) y sí la sensibilidad, la especificidad y el Brier (que en la clínica, sin esa información, serían algo peores). Manejo propuesto: AUC como principal; métricas con umbral en dos versiones (con y sin la información del pareo, o la versión de muestra única); declararlo.

---

## 10. Pareo: dónde influye

| Etapa | ¿Usa el pareo? |
|---|---|
| Alineamiento, conteo, VST | No |
| Filtro de expresión diferencial y ranking de Wald (`~ paciente + condición`) | **Sí** |
| Boruta, elastic net, WGCNA | No (muestras individuales) |
| Grupos de la validación cruzada (por paciente) | **Sí** |
| Bootstrap de la estabilidad (remuestrear pacientes) | **Sí** |
| Centrado por cohorte (promedio con las muestras pareadas) | **Sí** |
| Covariables técnicas (diferencias dentro del par) | **Sí** |
| Entrenamiento del clasificador | No (indirectamente: edad, sexo, tabaquismo balanceados entre clases) |
| Predicción y métricas | No (muestra por muestra, como en la clínica) |

- **Por qué parear en la expresión diferencial:** quita la variación entre pacientes. Ejemplo: gen X con normales 4, 7, 10 y tumores 5, 8, 11: sin parear, diferencia 1 frente a desvío 3 (no significativa); pareado, tres diferencias de +1 con desvío 0 (clarísima).
- **Por qué grupos por paciente:** (1) el test debe representar **pacientes nuevos**: tumor y normal de un paciente comparten genotipo y otras "firmas personales" (p. ej., deleción de GSTM1, genes de los cromosomas sexuales, HLA); con el normal en el entrenamiento y el tumor en la validación, la estimación queda sesgada (puede ir en cualquier dirección); (2) la expresión diferencial pareada y el centrado dentro de cada grupo necesitan pares completos.
- **Por qué el centrado necesita los pares:** el promedio debe caer en el medio entre normales y tumores (misma cantidad de cada uno). Ejemplo con TCGA (normales 4,3, tumores 5,3): solo pares → promedio 4,80 → −0,5 / +0,5; todas las muestras (518 tumores + 58 normales) → 5,20 → −0,9 / +0,1. En el test no se puede balancear por etiquetas (sería fuga), pero sí con los pares: alcanza saber qué pacientes tienen dos muestras.
- **Centrado vs. muestra única:** el centrado resta el promedio de **un gen** sobre **las muestras** de la cohorte (necesita muchas muestras); la muestra única resta el promedio de **genes de referencia** dentro de **la misma muestra** (estables, sin cambio tumor/normal, elegidos con el entrenamiento).
- El centrado se aplica **solo** en el clasificador final y el test (no dentro de una cohorte, donde no hay corrimiento entre cohortes).

---

## 11. Ganancia de información y razón de ganancia

- **Entropía:** `H = −p·log₂(p) − (1−p)·log₂(1−p)`. 0 si todos son de una clase; 1 bit si es mitad y mitad. Ejemplos: p = 0,75 → 0,811; p = 0,875 → 0,544.
- **Ganancia** = H(clase) − H(clase | variable) (la segunda es el promedio de la entropía de cada subgrupo, ponderado por su tamaño); es la **información mutua**. Ejemplo: 100 personas, 50 con ACV; edad > 60 (60 personas, 45 con ACV) vs. ≤ 60 (40, 5 con ACV) → H después = 0,704 → ganancia 0,296 bits.
- **Con un gen (continuo):** se prueban todos los cortes y se queda el de mayor ganancia. Ejemplo (4,0 N, 4,2 N, 4,3 T, 4,4 N, 5,0 T, 5,2 T): cortes 4,25 y 4,70 → 0,459 bits; 4,35 → 0,082.
- **Razón de ganancia (C4.5):** `SplitInfo = −Σ (nᵢ/n)·log₂(nᵢ/n)`; razón = ganancia / SplitInfo. Corrige el sesgo hacia variables con muchos valores: el **ID del paciente** da ganancia máxima (1 bit: 100 grupos puros de 1) pero SplitInfo = log₂(100) = 6,64 → razón 0,15; la edad: 0,296 / 0,971 = 0,305 → gana la edad. C4.5 la aplica solo entre variables con ganancia por encima del promedio.
- **Frente al Wald:** la ganancia usa solo el orden y un corte, sin supuestos de distribución, sin pareo; el Wald usa la magnitud y la variabilidad, con el modelo de conteos y el diseño pareado. Las dos son **univariadas** (no detectan redundancia; mRMR o elastic net sí).

---

## 12. Stacking y metaclasificador (ampliado paso a paso el 2026-12-07, pedido del usuario)

**Decisión vigente:** no se incluye en el TFM (suma complejidad sin responder la pregunta principal, la estabilidad del panel). Se explica porque se discutió y para poder justificar por qué no se usa.

### 12.1 La idea

Hay varios clasificadores distintos, cada uno con sus aciertos y errores. En lugar de quedarse con uno, o de hacerlos votar, se entrena **un modelo más** que aprende **cuánto confiar en cada uno**.
- **Nivel 1 (clasificadores base):** por ejemplo, regresión logística (RL), random forest (RF) y Naive Bayes (NB). Cada uno da, para cada muestra, una probabilidad de tumor: p_RL, p_RF, p_NB.
- **Nivel 2 (metaclasificador):** típicamente una regresión logística cuyas variables **no son genes, sino esas tres probabilidades**: `logit(p_final) = b₀ + w₁·p_RL + w₂·p_RF + w₃·p_NB`.
- **Diferencia con el voto o el promedio:** en el voto cada clasificador pesa igual y la regla está fija; en el stacking los pesos w se **aprenden de los datos**. Si RF acierta más, recibe más peso; si NB es casi una copia de RL, su peso baja.

### 12.2 Paso a paso, con un ejemplo de juguete

Supongamos 100 muestras de entrenamiento (50 pacientes, tumor y normal de cada uno) y una cohorte de test aparte.

**Paso 1. Partir el entrenamiento en k grupos** (por ejemplo, k = 5), **por paciente**: el tumor y el normal de un paciente van siempre al mismo grupo (si no, habría fuga: ver §9).

**Paso 2. Predicciones "fuera del grupo" de cada clasificador base.** Para cada grupo j = 1…5:
- se entrenan RL, RF y NB con los otros 4 grupos (80 muestras);
- con esos modelos se predicen las 20 muestras del grupo j, que no vieron.

Al terminar las 5 vueltas, **cada una de las 100 muestras tiene tres probabilidades predichas por modelos que no la vieron**. Por ejemplo (números inventados):

| Muestra | Clase real | p_RL | p_RF | p_NB |
|---|---|---|---|---|
| M1 | tumor | 0,92 | 0,80 | 0,60 |
| M2 | normal | 0,15 | 0,30 | 0,45 |
| M3 | tumor | 0,55 | 0,85 | 0,70 |
| M4 | normal | 0,40 | 0,10 | 0,35 |

**Paso 3. Entrenar el metaclasificador** con esa tabla: la respuesta es la clase real; las variables, las tres columnas de probabilidades. Supongamos que da (pesos ilustrativos, no ajustados): `logit = −4 + 3·p_RL + 5·p_RF + 0,5·p_NB`.
- Lectura: RF recibe el mayor peso (en la tabla rescata a M3, que RL dudaba, y a M4); NB casi no aporta (sus probabilidades están cerca de 0,5 y no agregan nada a lo que ya dicen los otros dos).

**Paso 4. Reentrenar cada clasificador base con las 100 muestras.** Los modelos de los grupos solo servían para fabricar la tabla del paso 2; para predecir casos nuevos se usan modelos entrenados con todo el entrenamiento.

**Paso 5. Predecir el test** (que no participó en nada de lo anterior):
1. cada base reentrenado da su probabilidad para una muestra nueva, por ejemplo p_RL = 0,90, p_RF = 0,70, p_NB = 0,40;
2. el metaclasificador las combina: logit = −4 + 3·0,90 + 5·0,70 + 0,5·0,40 = −4 + 2,7 + 3,5 + 0,2 = **2,4**;
3. p_final = 1 / (1 + e^−2,4) = **0,917** → tumor (con umbral 0,5).

El test **solo mide**: no se toca ningún peso con él.

### 12.3 Por qué el paso 2 tiene que ser "fuera del grupo"

Si el metaclasificador se entrenara con las predicciones de los base **sobre las mismas muestras con las que fueron entrenados**:
- RF casi memoriza el entrenamiento: daría p ≈ 0,99 a cada tumor y p ≈ 0,01 a cada normal;
- el metaclasificador vería que RF "acierta todo" y le daría casi todo el peso;
- en el test, RF ya no da 0,99 sino, por ejemplo, 0,70, y el peso exagerado hace que la combinación funcione **peor** que un clasificador solo.

Con las predicciones fuera del grupo, cada base se ve como se va a comportar con datos nuevos, y los pesos reflejan eso. Es la misma lógica de la fuga de información (§9).

### 12.4 Cuánto cuesta

- Un clasificador solo: 1 ajuste.
- Stacking con 3 bases y k = 5: 3 × 5 (paso 2) + 1 (meta) + 3 (paso 4) = **19 ajustes**.
- Si además el rendimiento se estima con una validación cruzada externa (5 grupos × 10 repeticiones), todo lo anterior va **adentro** de cada grupo externo (validación cruzada anidada): 50 × 19 = **950 ajustes**, más la elección de n.

### 12.5 Qué es y qué no es, en este TFM

- Stacking combina **clasificadores** (correspondería al paso C, donde tenemos regresión logística con ridge como principal y random forest como secundario).
- El consenso del procedimiento S combina **métodos de selección de genes** (Boruta, elastic net, Wald). Es otra familia de ensambles (selección por ensamble: Saeys, Abeel y Van de Peer, 2008). El stacking no cambia qué genes entran al panel, así que no resuelve la redundancia entre genes.
- Por qué no se incluye: con cientos de genes que separan tumor y normal sin error (diagnóstico del 07/12), un solo clasificador ya debería discriminar casi perfecto; el stacking agregaría ajustes y decisiones sin mejorar lo que mide el objetivo 4 (estabilidad).

### 12.6 Referencias (por verificar en la tabla de respaldo bibliográfico)

- Wolpert (1992), *Stacked generalization*, Neural Networks 5: 241–259 (origen del método).
- Breiman (1996), *Stacked regressions*, Machine Learning 24: 49–64 (pesos no negativos para el metamodelo).

### 12.7 WEKA (mencionado en la actividad)

Programa en Java (Universidad de Waikato) con interfaz gráfica; J48 = su implementación de C4.5 (usa razón de ganancia, no Gini); REPTree = árbol rápido. En genómica se prefieren scripts en R o Python por reproducibilidad.

---

## 13. Descarga de TCGA y CPTAC desde el GDC: qué hacemos y por qué (`scripts/descargar_gdc.R`)

### 13.1 Qué necesitamos

De TCGA-LUAD y CPTAC-3 necesitamos:
1. **Los números:** cuántas lecturas tiene cada gen en cada muestra (matriz de conteos).
2. **La "etiqueta" de cada muestra:** de qué paciente es y si es tumor o normal. Sin eso no se puede parear, entrenar ni evaluar.

**Analogía:** el GDC es una biblioteca. Los **archivos de conteo** son los libros; los **metadatos** son el catálogo (fichas que dicen de qué paciente es cada archivo, qué tipo de muestra, etc.). El script consulta el catálogo, baja los libros que interesan y arma tablas que juntan ambas cosas.

**Cómo se organiza el GDC (de lo general a lo particular):** proyecto (TCGA-LUAD, CPTAC-3) → caso = paciente (TCGA-05-4244; C3N-02145) → muestra = pieza de tejido (TCGA-05-4244-**01**A tumor / -**11**A normal) → alícuota = tubo de ARN secuenciado (TCGA-05-4244-01A-01R-1107-07; CPT0118600006) → archivo = resultado del pipeline para esa alícuota. **Un archivo = una alícuota = una columna de la matriz.**

**Código de barras de TCGA** (`TCGA-02-0001-01C-01D-0182-01`): proyecto, centro que aportó la muestra, participante, **tipo de muestra** (01–09 tumores: 01 = Primary Solid Tumor; 10–19 normales: 11 = Solid Tissue Normal), vial, porción, analito (D = ADN, R = ARN), placa, centro de secuenciación. Fuentes: "TCGA Barcode" (GDC Docs) y "Sample Type Codes" (GDC). El script no depende del código de barras: usa el campo `sample_type` de la API.

**Los dos tipos de información que se descargan:**
- **Metadatos** (la API responde en JSON: llaves `{}` = objeto, corchetes `[]` = lista). Ejemplo real del normal de TCGA-44-6146: `file_id` efb3bf8d-…, alícuota TCGA-44-6146-11A-01R-1858-07, muestra TCGA-44-6146-11A, `sample_type` "Solid Tissue Normal". En palabras: "este archivo viene de la alícuota …, que es de la muestra normal del paciente TCGA-44-6146". Los metadatos clínicos de cada paciente incluyen `demographic` (sexo, raza, etnia, estado vital), `exposures` (tabaquismo, paquetes-año) y `diagnoses` (una **lista** de diagnósticos).
- **Archivos de conteo:** uno por alícuota, ~60 000 filas (una por gen); columnas `gene_id`, `gene_name`, `gene_type`, `unstranded`, `stranded_first`, `stranded_second`, TPM y FPKM; 4 filas de resumen `N_` (no alineadas, multimapeo, sin gen, ambiguas).

### 13.2 El recorrido del script, con un ejemplo de juguete

CPTAC-3 con 5 archivos hipotéticos:

| Archivo | Paciente | Órgano y enfermedad | Tipo de muestra |
|---|---|---|---|
| F1 | P1 | Pulmón, adenocarcinoma | Tumor |
| F2 | P1 | Pulmón, adenocarcinoma | Normal |
| F3 | P2 | Riñón, carcinoma | Tumor |
| F4 | P3 | Pulmón, escamoso | Tumor |
| F5 | P4 | Pulmón, adenocarcinoma | Tumor |

1. **¿Qué pacientes interesan?** La función `consultar_casos()` le pregunta al servidor del GDC: "¿qué pacientes de CPTAC-3 tienen pulmón **y** adenocarcinoma?". Respuesta: {P1, P4}.
2. **¿Qué archivos hay?** La función `consultar_archivos()` le pide al GDC los archivos de conteo ("STAR - Counts", acceso abierto) **con el mismo filtro de órgano y enfermedad incluido en la consulta**, así que el GDC devuelve directamente F1, F2 y F5. Como control, el script verifica que todos esos archivos sean de pacientes de la lista del paso 1.
3. *(Versión anterior, descartada el 2026-11-06.)* Se usaba `GDCquery` (TCGAbiolinks), que traía **todos** los archivos del proyecto (F1–F5) porque no filtra por órgano ni enfermedad, y después nuestro código los recortaba con un vector booleano (`cases.submitter_id %in% casos$paciente`). Con CPTAC-3, `GDCquery` falló antes de poder recortar (algunos de sus 2968 archivos no tienen `sample_type`), y se pasó a consultar la API directamente para las dos cohortes.
4. **Tabla de diseño:** una fila por archivo que quedó (F1 P1 tumor pareado; F2 P1 normal pareado; F5 P4 tumor no pareado). F3 y F4 no aparecen: ese es el efecto de la consulta del paso 1 sobre las filas del diseño (y sobre las columnas de la matriz y las filas del resumen). Los genes (filas de la matriz) no cambian.
5. **Descarga** de F1, F2 y F5 en lotes (el GDC devuelve un .tar.gz), con verificación MD5.
6. **Matriz:** una columna por archivo descargado, una fila por gen; cada celda = lecturas de ese gen en esa muestra (columna `unstranded`).
7. **Datos clínicos** de P1 y P4 agregados como columnas del diseño.

**Datos reales:** CPTAC-3 tiene 2968 archivos "STAR - Counts" de muchos órganos (pulmón 652, riñón 521, útero 493, páncreas, piel, cerebro, …); en pulmón hay adenocarcinoma (446) y escamoso (206). Quedan 446. En TCGA-LUAD el filtro casi no cambia nada (el proyecto ya es de adenocarcinoma de pulmón); se aplica por coherencia.

### 13.3 El campo `diagnosis_is_primary_disease`

- Cada paciente tiene en el GDC algo parecido a una **historia clínica**; una sección es la **lista de diagnósticos**: cada registro de un diagnóstico de cáncer es una entrada, con campos como tipo de cáncer, órgano, edad y estadio.
- En TCGA-LUAD, 232 de 543 pacientes tienen más de una entrada (hasta 6). Ejemplo real, TCGA-44-6146:

| Entrada | Qué es | Órgano | Edad | Estadio | `diagnosis_is_primary_disease` |
|---|---|---|---|---|---|
| 1 | Registro posterior del mismo cáncer (recidiva o seguimiento) | No informado | 65,7 años | — | FALSE |
| 2 | El adenocarcinoma de pulmón por el que entró al estudio | Pulmón | 64,0 años | IIB | **TRUE** |
| 3 | Otro cáncer | Próstata | — | — | FALSE |

- Necesitamos la entrada 2 (edad al diagnóstico y estadio del tumor secuenciado), pero **no está primera**: tomar "la primera" daría la edad equivocada y ningún estadio.
- `diagnosis_is_primary_disease` es una marca de sí/no (TRUE/FALSE) que pone el propio GDC en cada entrada: **"esta es la enfermedad principal del estudio"**. El script toma la entrada marcada con TRUE (480 de 543 pacientes de TCGA; 63 no tienen entradas de diagnóstico). Respaldo, en orden: la que dice adenocarcinoma y pulmón; la que dice adenocarcinoma; la primera. La columna `criterio_diagnostico` registra qué regla se usó en cada paciente. En CPTAC hay una sola entrada por paciente.
- **Importante:** este campo sirve para elegir **el diagnóstico correcto** (de dónde sacar la edad y el estadio). **No** elige la muestra ni el archivo: eso es otro problema (los duplicados, 13.5).

### 13.4 Para qué sirven los datos clínicos

**No entran en los clasificadores**, por dos razones:
1. El panel tiene que ser **de genes**: queremos saber si la expresión distingue tumor de normal.
2. En el diseño pareado no informan nada: el tumor y el normal de un paciente tienen la misma edad, sexo y tabaquismo. En la expresión diferencial, el término `paciente` absorbe todo lo propio de cada persona.

**Sí sirven para:**

| Uso | Para qué | Dónde va |
|---|---|---|
| Describir las cohortes | Tabla de edad, sexo, tabaquismo, estadio y ascendencia por cohorte (lo exigen TRIPOD y STARD) | Resultados ("tabla 1") |
| Comparar las cohortes | En qué difieren Seo, TCGA y CPTAC (p. ej., más no fumadores en Seo) | Discusión |
| **Robustez del panel por subgrupos** | ¿El AUC es parecido en fumadores y no fumadores, estadio I y III, hombres y mujeres, por ascendencia? Si cae mucho en un subgrupo, el panel no es general (el problema de la interacción) | Resultados, análisis de robustez |
| Control de calidad | Detectar pacientes mal clasificados o inconsistentes | Antes del análisis |

En resumen: no corrigen nada dentro de los modelos; sirven para **describir** a quiénes estudiamos y **verificar** que el panel no funciona solo en un tipo de paciente.

**Datos clínicos disponibles por cohorte:** edad, sexo, tabaquismo y estadio en las tres; raza solo en TCGA y CPTAC (Seo: todos coreanos); paquetes-año y estado vital solo en TCGA y CPTAC. Hay que armonizar categorías (tabaquismo: nunca / exfumador / fumador actual; estadio: IA, IB, …).

### 13.5 Duplicados en TCGA

- Ejemplo real: TCGA-44-3918 tiene 3 archivos de tumor (alícuotas …-01A-01R-**1107**-07, …-01B-02R-**A277**-07 y …-01A-01R-**A278**-07); TCGA-44-6146, 3 de tumor y 1 normal.
- Las placas A277/A278 parecen un re-secuenciado posterior, posiblemente de muestras **FFPE** (fijadas en formol e incluidas en parafina; el ARN suele estar más degradado que en tejido congelado). El diseño incluye la columna `is_ffpe`.
- En el diseño aparecen como varias filas del mismo paciente y condición con `duplicado = si`; en la matriz, como varias columnas del mismo tumor.
- **Pendiente:** regla para quedarse con un archivo por paciente y condición (p. ej., descartar FFPE y, entre los congelados, el de la placa original).

### 13.6 Origen de cada columna de `diseno_<proyecto>.tsv`

| Columnas | Origen |
|---|---|
| `file_id`, `file_name`, `md5`, `tamano`, `alicuota`, `muestras`, `sample_type`, `is_ffpe`, `paciente` | Resultado de `GDCquery` (metadatos de cada archivo) |
| `condicion` | Calculada a partir de `sample_type` (Primary Tumor → tumor; Solid Tissue Normal → normal; otro → otro) |
| `pareado`, `n_archivos_paciente_condicion`, `duplicado` | Calculadas agrupando por paciente |
| `case_id`, `sexo`, `raza`, `etnia`, `estado_vital`, `edad_diagnostico`, `estadio`, `diagnostico`, `n_diagnosticos`, `criterio_diagnostico`, `tabaquismo`, `paquetes_anio` | Consulta de casos y clínica (`consultar_casos()`) |
| `proyecto` | Argumento del script |

### 13.7 El pareo y los clasificadores

- **El clasificador en sí no usa el pareo:** cada muestra es una fila independiente (etiqueta + genes), al entrenar y al predecir.
- El pareo aparece **alrededor** del clasificador:
  1. **Qué muestras entran:** solo las de pacientes con el par completo.
  2. **Grupos de la validación cruzada:** el tumor y el normal de un paciente van al mismo grupo (clasificador interno que elige n y ajuste de hiperparámetros).
  3. **Centrado por cohorte:** el promedio se calcula con las muestras pareadas.
- Consecuencia indirecta de (1): edad, sexo y tabaquismo quedan perfectamente balanceados entre tumor y normal; el clasificador no puede aprenderlos por accidente.

## 14. Kruskal-Wallis, η²_H y la medida A en el control de calidad técnico (2026-11-09)

Contexto: la capa 1b de `scripts/control_calidad_gdc.R` y `scripts/relacionar_metadatos_qc.R` usan Kruskal-Wallis para medir si los grupos que define un campo (placa, hebra, `preservation_method`…) difieren en las métricas técnicas. Fundamentos según la Actividad 09 (pruebas no paramétricas: Mann-Whitney, pág. 20–22; Kruskal-Wallis, pág. 30–33).

### 14.1 Las métricas técnicas (8)

| Métrica | Qué mide | Cálculo |
|---|---|---|
| `pct_asignadas` | Lecturas que caen en un gen (las que se usan) | asignadas / total × 100 |
| `pct_sin_gen` | Lecturas que mapean donde no hay exón anotado | N_noFeature / total × 100 |
| `pct_sin_mapear` | Lecturas sin lugar en el genoma | N_unmapped / total × 100 |
| `pct_multimapeo` | Lecturas que mapean en varios lugares | N_multimapping / total × 100 |
| `pct_ambiguas` | Lecturas donde se superponen dos genes | N_ambiguous / total × 100 |
| `frac_hebra2` | Protocolo con o sin hebra | stranded_second / (first + second) |
| `genes_detectados` | Genes con al menos 1 lectura | columna de la matriz > 0 |
| `lecturas_totales_M` | Profundidad | suma de las 5 categorías, en millones |

"Total" es la suma de las 5 categorías de STAR: cada lectura cae en exactamente una, así que los cinco porcentajes suman 100.

**Criterio (implícito, pendiente de declarar):** todas las medidas por archivo derivables del resumen de STAR (las 5 categorías y la hebra son exhaustivas) más una de la matriz (`genes_detectados`). No se incluyeron otras medidas clásicas de la matriz: % mitocondrial, % ribosomal, % del gen más expresado. Tampoco los resultados de FastQC que trae el GDC, que hoy están como campos de metadatos.

### 14.2 Qué prueba Kruskal-Wallis

- Se juntan todas las observaciones, se ordenan y cada una recibe su rango (1 … N).
- **H₀: F₁ = … = F_K.** Bajo H₀ los rangos son intercambiables: es como repartir al azar un mazo numerado del 1 al N entre los grupos.
- **Estadístico:** H = 12/(N(N+1)) · Σ R_k²/n_k − 3(N+1), donde R_k es la suma de rangos del grupo k. Bajo H₀, H ~ χ²_{K−1}.
- **Es una prueba global:** dice si *algún* grupo tiende a tener valores más altos o más bajos, no cuál (para eso: medianas por grupo, o Dunn en la Actividad 09). Compara todos los grupos entre sí, **no "un grupo contra el resto"**.
- **Analogía con InsectSprays (Actividad 09):** el insecticida es el valor de un campo (FFPE / OCT / Unknown), los insectos muertos son la métrica técnica de cada archivo, y H₀ es que el campo no tiene relación con la métrica.

**Relación con ANOVA:** la pregunta es parecida, pero no idéntica.

| | ANOVA | Kruskal-Wallis |
|---|---|---|
| H₀ | Medias iguales | Distribuciones iguales |
| En la práctica detecta | Diferencias de media | Que un grupo tienda a estar más arriba: P(X > Y) ≠ ½ |
| Usa | Los valores | El orden (rangos) |
| Supuestos | Normalidad y varianzas iguales | Muestras independientes |

### 14.3 Por qué rangos y no ANOVA

ANOVA compara la variación **entre** medias de grupos con la variación **dentro** de los grupos (F = entre / dentro). Hay tres problemas con nuestras métricas:

1. **Un valor extremo arruina a ANOVA.** Ejemplo: el grupo A tiene 9 archivos con 4–6 % y uno roto con 90 %; el grupo B, 10 archivos con 6–8 %.

   | | Media | Mediana | ANOVA p | Kruskal-Wallis p |
   |---|---|---|---|---|
   | A con el roto | 13,45 | 5,05 | **0,44** | **0,002** |
   | A sin el roto | — | — | 0,000003 | 0,0002 |

   El 90 sube la media de A por encima de la de B y además infla la variación "dentro". Para Kruskal-Wallis, el 90 es solo "el más alto" y recibe el mismo rango que un 9 %. En nuestros datos hay archivos rotos (placa A96R, BAM vacío en Galaxy).
2. **No hay normalidad:** son porcentajes acotados (0–100), pegados al 0 y con cola a la derecha. El p-valor de ANOVA supone normalidad; el de Kruskal-Wallis sale de la distribución de los rangos bajo intercambio.
3. **La escala:** con ANOVA, el p cambia si se usa % o log(%) (1,2 × 10⁻⁵ contra 2,2 × 10⁻⁵ en un ejemplo). Con rangos es idéntico (0,00066 en ambos), porque cualquier transformación que conserve el orden no cambia los rangos. Así, el mismo procedimiento sirve para las 8 métricas sin elegir una transformación para cada una.

**Lo que se pierde:**
- **La distancia.** Si 3 FFPE están en 58–62 % o en 6,1–6,3 % (y en ambos casos son los 3 más altos), H es la misma. Kruskal-Wallis responde "¿tiende a estar más arriba?", no "¿cuánto?"; el "cuánto" lo dan las medianas por grupo.
- **Algo de potencia.** Con datos normales, Kruskal-Wallis necesita ~5 % más de muestras que ANOVA (eficiencia 3/π ≈ 0,955). Con colas y extremos, Kruskal-Wallis es mucho mejor.

### 14.4 Familias de campos (`relacionar_metadatos_qc.R`)

Hay dos pasos separados:
1. **Familias, por firma, sin Kruskal-Wallis.** Cada campo se prepara: vacío → "(sin dato)"; grupos de menos de 3 archivos → "(otros)"; si "(otros)" queda con menos de 3, esos archivos se excluyen. Después cada valor se reemplaza por un número según el orden de aparición, y la secuencia de números en el orden de los archivos es la **firma**. Campos con la misma firma forman una familia. Ejemplo: `tissue_source_site.code` (44, 44, 50, 50, 55) y `.name` (Christiana, Christiana, Pittsburgh, Pittsburgh, IGC) tienen la misma firma (1, 1, 2, 2, 3).
2. **Prueba: un Kruskal-Wallis por familia, por métrica y por cohorte.** Como Kruskal-Wallis solo depende de qué archivos están juntos (no del nombre de los grupos), los campos de una familia darían exactamente la misma H: probar una vez evita repetir la cuenta, y el informe lista todos los nombres. Límite: dos campos que difieren en un solo archivo quedan en familias distintas.

Como se hacen muchas pruebas, se corrige con el q de Benjamini-Hochberg, que cumple el papel del Bonferroni de Dunn en la Actividad 09, pero es menos estricto.

### 14.5 Ejemplo numérico de H

8 archivos, inventados: 5 OCT y 3 FFPE.

| % sin gen | 3,0 | 3,9 | 4,1 | 4,5 | 4,8 | 5,2 | 58 | 62 |
|---|---|---|---|---|---|---|---|---|
| Grupo | OCT | OCT | OCT | FFPE | OCT | OCT | FFPE | FFPE |
| Rango | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |

- Sumas de rangos: R_OCT = 17 y R_FFPE = 19.
- Esperado bajo H₀, n_k(N+1)/2: OCT 22,5 y FFPE 13,5. FFPE concentra rangos altos.
- H = 12/72 · (17²/5 + 19²/3) − 27 = **2,69**, con 1 grado de libertad, p ≈ 0,10. No rechaza: un FFPE se mezcla con los OCT y hay muy pocos datos.
- **Dato real** (`preservation_method`, TCGA, % sin gen):

  | Grupo | n | Mediana |
  |---|---|---|
  | Unknown | 469 | 4,0 % |
  | OCT | 72 | 5,9 % |
  | FFPE | 11 | 61,7 % |

  H = 92,6, con 2 grados de libertad, p ≈ 8 × 10⁻²¹.

### 14.6 η² sobre rangos, desde cero

η² = qué fracción de **cómo están ordenados los archivos** se explica sabiendo a qué grupo pertenece cada uno.

**Ejemplo:** 10 archivos, 8 normales (rangos 1–8) y 2 FFPE (rangos 9 y 10). El rango medio es 5,5.
- **A. Variación total:** Σ (rango − 5,5)² = **82,5**.
- **B. Variación explicada por el grupo:** la mejor predicción del rango de un archivo es el rango medio de su grupo (FFPE 9,5; normales 4,5).
  - FFPE: 2 × (9,5 − 5,5)² = 32
  - Normales: 8 × (4,5 − 5,5)² = 8
  - Explicada: **40**
- **C.** η² = 40 / 82,5 = **0,48**. Lo no explicado (42,5) es la variación dentro de los grupos: los normales siguen ocupando del 1 al 8.

**Relación con H:** sin empates, **H = (N − 1) · η²**.

### 14.7 La corrección por azar: η²_H

- **El problema:** aun sin ningún efecto, los rangos medios de los grupos nunca salen exactamente iguales, así que η² > 0. En el extremo, si cada archivo es su propio grupo (un identificador), η² = 1 sin significar nada.
- **Cuánto explica el azar en promedio:** como H ~ χ²_{K−1} bajo H₀, su media es **K − 1** (comprobado por simulación: H media de 31,9 con 33 grupos y de 0,99 con 2 grupos, N = 552). Con H = (N−1)·η²:

  **η² esperado por azar = (K − 1) / (N − 1)**

  | Caso | η² por azar |
  |---|---|
  | 2 grupos, N = 552 | 0,002 |
  | 3 grupos, N = 552 | 0,004 |
  | 33 hospitales, N = 552 | **0,058** |
  | K = N | 1 |

- **La corrección,** igual que el R² ajustado: se resta lo del azar y se reescala para que el máximo siga siendo 1.

  η²_H = [η² − (K−1)/(N−1)] / [1 − (K−1)/(N−1)] = **(H − K + 1) / (N − K)**

  Con los ejemplos:
  - 10 archivos: (0,485 − 0,111)/(1 − 0,111) = 0,42.
  - `preservation_method`: 0,168 → **0,165**.
  - 33 hospitales sin efecto: ≈ 0.

  Puede dar levemente negativo, y se lee como "nada".
- **Nombre:** esta fórmula es **η²_H** (Tomczak & Tomczak, 2014). En los scripts quedó rotulada por error como "épsilon²". ε²_R es otra medida: H/(N−1), el η² sin corregir. Pendiente: renombrar la columna a `eta2_H`.

### 14.8 Lo que η²_H NO resuelve: grupos chicos

Hay dos fuentes distintas de comparación injusta:

| Fuente | ¿La corrige η²_H? |
|---|---|
| El número de grupos (K): el azar explica más con más grupos | **Sí** |
| El tamaño de cada grupo: un grupo chico, aunque esté perfectamente separado, explica poco de la variación total | **No** |

La corrección resta una cantidad que depende solo de K y N. Dos campos con el mismo K y N reciben el mismo descuento, así que su orden no cambia.

**El techo según el tamaño del grupo.** Si un grupo de m archivos ocupa exactamente los m rangos más altos (N = 552), η²_H máximo es:

| Tamaño del grupo | η²_H máximo |
|---|---|
| 11 | 0,057 |
| 55 | 0,268 |
| 138 | 0,562 |
| 276 | 0,750 |

Con 100 archivos y 2 FFPE en los rangos 99 y 100 (la separación perfecta), η² = 4900/83.325 = **0,059**, contra 0,48 con 10 archivos. Lo que pesa es la dispersión de los 98 normales, que saber el grupo no explica.

**Con datos reales:**
- FFPE contra el resto: H = 32,3, η²_H = **0,057**. Es el techo: aunque tuvieran 99 % sin gen, no subiría.
- En el campo completo (3 grupos, η²_H 0,165), el aporte por grupo es Unknown 0,023, **OCT 0,087** y FFPE 0,057. OCT (72 archivos, mediana 5,9 % contra 4,0 % de Unknown) aporta más que FFPE.

**Ejemplo de orden equivocado** (dos campos de 2 grupos, N = 552):

| | Campo X: 11 FFPE en ~60 % contra el resto en ~4 % | Campo Y: dos mitades de 276 con un corrimiento leve |
|---|---|---|
| A | 1,00 | 0,67 |
| η²_H | **0,057** | **0,083** |

Y queda primero, pero X es el problema técnico real. **Analogía:** 2 basquetbolistas en un curso de 100 alumnos explican poco de la variación de altura del curso (η²), aunque los 2 sean más altos que los 98 restantes (A = 1).

### 14.9 La medida A: un grupo contra el resto

A = U / (n₁·n₂) = **P(un archivo del grupo tenga un valor mayor que uno del resto)**. Es la interpretación de U de Mann-Whitney (Actividad 09, pág. 22).

- **Lectura:** A = 0,5, el grupo no se distingue; A = 1, todos los del grupo superan a todos los del resto; A = 0, todos quedan por debajo.
- **No depende del tamaño del grupo.** Para FFPE contra el resto en TCGA hay 11 × 541 = 5951 pares, el FFPE gana en todos: A = **1,0** (p ≈ 10⁻⁸).
- **Uso propuesto, complementario:** A para encontrar **grupos raros**, aunque sean chicos (lo que importa en control de calidad); η²_H para encontrar **campos que estructuran** toda la cohorte. Pendiente de aprobación: agregar a `relacionar_metadatos_qc.R`, para cada familia, el grupo más distinto del resto con su A y su p, y ordenar por |A − 0,5|.

## 15. Hebra (strandedness), placas y otros conceptos del control de calidad técnico (2026-11-10)

### 15.1 El código de la alícuota de TCGA y qué es una placa

```
TCGA - 44  - 2656 - 01 A  - 02 R  - A278 - 07
       │     │      │  │    │  │    │      └ centro que secuenció (07 = UNC)
       │     │      │  │    │  │    └ PLACA
       │     │      │  │    │  └ tipo de analito (R = ARN)
       │     │      │  │    └ porción (pedazo de tejido)
       │     │      │  └ vial (A = primero, B = segundo…)
       │     │      └ tipo de muestra (01 = tumor primario, 11 = normal, 02 = recurrente)
       │     └ paciente
       └ hospital de origen (tissue source site)
```

- **Placa:** el soporte con pocillos donde el laboratorio procesa juntas muchas alícuotas (extracción, librería, secuenciación), en la misma tanda, con los mismos reactivos y el mismo día. Todos los archivos de una placa comparten condiciones técnicas: si algo salió distinto en esa tanda, sale distinto en todos. Es una fuente clásica de **efecto de lote**.
- **A277, A278, A24H, A96R** son números de placa, no códigos de muestra.
  - **A277:** 11 tumores re-secuenciados con hebra, del vial **01B/01C** conservado en **FFPE**.
  - **A278:** 11 tumores re-secuenciados con hebra, del **mismo vial 01A** que su archivo original. Son duplicados del mismo tumor, con dos protocolos.
  - **A24H:** 30 archivos sin hebra con un leve desbalance de hebra (§15.2).
  - **A96R:** un solo archivo nuestro, con depleción de ribosomal y 75 pb, secuenciado en 2024.
- En CPTAC el código de la alícuota (`7316UP-485-1104772`) no tiene bloque de placa.

### 15.2 La hebra (strandedness), con la Actividad 41

**Respecto de qué se mide la orientación:** respecto del **gen anotado en el genoma de referencia**. El FASTA de referencia representa la hebra codificante de los genes de la hebra *forward*, y el GTF dice en qué hebra está cada gen. Una lectura alineada sobre un gen es **sentido** si su orientación coincide con la del gen y **antisentido** si es la opuesta.

**Qué distingue a los protocolos:** de qué hebra viene R1 en cada fragmento.
- **Con hebra, dUTP** (Actividad 41: kit Kapa mRNA HyperPrep; también TruSeq Stranded y NEBNext Ultra Directional). La segunda hebra del cDNA incorpora dUTP y no se amplifica, así que solo se secuencia la información de la primera hebra, antisentido respecto del ARNm. **R1 es siempre antisentido** y R2 sentido. Es el caso "reverse": RF en HISAT2, opción 2 en featureCounts (Actividad 42).
- **Sin hebra** (TCGA original): se secuencian fragmentos de las dos hebras del cDNA en igual proporción. En la mitad de los fragmentos R1 cae sentido y en la otra mitad, antisentido.

**Las 3 columnas de conteos del archivo de STAR (GDC):**

| Columna | Cuenta los fragmentos… |
|---|---|
| `unstranded` | sin importar la orientación |
| `stranded_first` | donde R1 cae **sentido** respecto del gen |
| `stranded_second` | donde R1 cae **antisentido** (patrón dUTP) |

**Fracción de hebra** (capa 1b) = `stranded_second / (stranded_first + stranded_second)`, sumada sobre todos los genes.

| Librería | unstranded | first | second | Fracción |
|---|---|---|---|---|
| Sin hebra (resto de TCGA) | 1000 | ~500 | ~500 | ~0,50 |
| Con hebra dUTP (A277, A278, A96R, CPTAC) | 1000 | ~50 | ~950 | ~0,95 |
| A24H (sin hebra, con desbalance) | 1000 | ~517 | ~483 | ~0,48 |

- **Con hebra no da 1** porque siempre queda algo en la orientación opuesta: ADN genómico, transcripción antisentido real, genes superpuestos.
- **"Re-secuenciación con hebra"** (A277/A278): tumores que ya tenían un archivo sin hebra en una placa vieja y años después se volvieron a secuenciar con un protocolo con hebra. Por eso son duplicados.
- **Desbalance leve (A24H):** debería dar 0,500 y da 0,483, en 23 de 30 archivos, mientras el resto de TCGA está entre 0,497 y 0,500. La causa es desconocida (detalle del protocolo de esa tanda, ADN genómico, kit). Los conteos del GDC usan `unstranded` (la suma de ambas), así que no los altera directamente; su efecto sobre la expresión se verá en la capa 4.
- El GDC cuenta **todo como sin hebra** (columna `unstranded`), aunque la librería sea con hebra. Es la columna que usa nuestra matriz.

### 15.3 Pruebas contra tamaños del efecto

| | Hipótesis nula | Compara | Tamaño del efecto |
|---|---|---|---|
| Kruskal-Wallis | **Todos** los grupos del campo tienen la misma distribución | Todos contra todos | η²_H (§14.7) |
| Mann-Whitney | **El grupo y el resto** tienen la misma distribución | Un grupo contra el resto | A (§14.9) |
| Fisher sobre extremos | El grupo tiene la **misma proporción de extremos** que el resto | Un grupo contra el resto, solo en las colas | Proporción de extremos |
| Fisher de confusión | El grupo tiene la **misma proporción de tumores/normales** que el resto | Composición del grupo | Proporción de tumores |

Los p-valores dicen si se rechaza la hipótesis nula. A, η² y las proporciones dicen **cuánto** difieren.

### 15.4 Detección de extremos: por cohorte y por métrica

1. Para cada **cohorte** por separado y cada **métrica** por separado: mediana y MAD.
2. Extremo = |z robusto| > 5, con z = (valor − mediana)/MAD.
3. Para cada grupo, tabla de 2×2 (extremo sí/no × en el grupo sí/no), Fisher unilateral, q de BH sobre todas las pruebas.
4. Se señala si q < 0,05 y hay al menos 3 extremos.

- **Por qué por cohorte:** CPTAC tiene ~42 % sin gen por su protocolo. Juntando cohortes, todos los archivos de una cohorte serían "extremos" y el efecto de cohorte taparía todo (A277 se perdería).
- **Por qué mediana y MAD:** la media y la desviación estándar se inflan con los mismos archivos raros que se buscan.
- **Ejemplo real** (% sin gen, TCGA): mediana 4,37 %, MAD 1,86, umbral 13,67 %; 16 extremos, todos de A277 (11) o A278 (5). La tabla de A277 es [[11, 0], [5, 536]], p = 1,3 × 10⁻¹⁹. Lo esperado por azar sería 0,3 extremos.
- **"Extremo" no es "grave":** en una métrica muy pareja (fracción de hebra en TCGA, MAD 0,0012), una diferencia chica (0,483 contra 0,499) ya supera las 5 MAD. La señal dice que el grupo **concentra extremos**; la magnitud hay que leerla en las medianas.

### 15.5 Archivo suelto contra efecto de lote (A96R)

- Un **efecto** es algo que se repite en todos los archivos que comparten la causa. A277: 11 archivos FFPE, los 11 con mucho % sin gen. Es evidencia.
- Con **un solo archivo** (A96R) no se puede distinguir entre el protocolo distinto, algo de esa muestra (ARN degradado, poca pureza) o un problema puntual de la corrida.
- **Analogía:** un alumno saca 2. Se sabe que *ese alumno* tuvo un mal resultado, pero no se puede decir que "el aula 5 tiene un efecto" si es el único alumno del aula.
- **Consecuencia:** A96R se trata como **archivo individual**, con un criterio de exclusión de archivos declarado de antemano, no como efecto de lote. Es el único archivo de tumor de su paciente.

### 15.6 Confusión entre lo técnico y lo biológico

- El clasificador usa **cualquier** diferencia que separe tumor de normal, sin distinguir si es biológica o técnica.
- **Confusión:** una variable técnica va pegada a la condición, y sus efectos no se pueden separar. Ejemplo exagerado: si todos los tumores fueran FFPE y todos los normales congelados, el clasificador separaría FFPE de congelado y daría un AUC alto por la razón equivocada.
- **En nuestros datos:** los 22 archivos de A277/A278 son **todos tumores** (0 normales), contra 474 tumores y 54 normales en el resto de TCGA.
- **Un efecto técnico no confundido** (repartido entre tumores y normales como el resto) es molesto, pero el clasificador no lo puede usar para separar condiciones. **Uno confundido** es el peligroso: se excluye o se trata con un criterio declarado antes de entrenar.
- **Medición** (`relacionar_metadatos_qc.R`): tabla de 2×2 (en el grupo / en el resto × tumor / normal), Fisher bilateral, q de BH. "Confundido" = q < 0,05.

### 15.7 Para qué sirve detectar efectos técnicos (orden de importancia)

| Uso | Cuándo | Qué decide |
|---|---|---|
| Qué archivos entran | Ahora (paso 5) | Exclusiones y duplicados, con criterios declarados de antemano |
| Confusión técnica contra tumor/normal | Ahora | Si hay que excluir o corregir para que el clasificador no aprenda el artefacto |
| Efecto de cohorte (poli-A contra depleción de ribosomal) | Ya incorporado | Diseño LOCO y centrado por cohorte; genes que difieren por protocolo (p. ej., histonas sin cola poli-A) |
| Genes del panel sensibles a lo técnico | Después de tener el panel | Marcar y reportar (el LOCO ya prueba la reproducibilidad) |

## 16. Galaxy: historias, almacenamientos, purga y controles de la producción (2026-11-23)

- **Historia:** la "carpeta" de Galaxy donde quedan los datasets. Un workflow usa datasets de la historia en que corre; por eso cada historia necesita su GTF. Producción: una historia por servidor (D2).
- **Almacenamientos:** permanente (cuota de 268 GB por servidor) y temporal (se borra solo: 30 días en .org, 60 en .eu). Una historia tiene un almacenamiento "preferido" (donde va lo que se sube); una invocación puede mandar intermedios y salidas a almacenamientos distintos. El GTF del piloto venció porque la historia tenía preferido el temporal.
- **Purgar:** borrar de forma permanente y liberar espacio (no se deshace). Galaxy guarda cada archivo físico una vez; si dos elementos lo comparten (p. ej., el FASTQ y su copia en la colección aplanada), el espacio se libera recién cuando se purgan los dos (D5).
- **UUID:** identificador único de 32 caracteres hexadecimales. La versión está escrita dentro del código (primer dígito del tercer bloque): versión 4 = al azar; versión 5 = calculado a partir de un nombre (el mismo nombre da el mismo UUID). Galaxy exige versión 4; el generador toma el UUID calculado del nombre y le pone la marca de versión 4 (reproducible y válido; error y corrección del 22/11).
- **Parámetros completados por el servidor:** lo que el `.ga` no fija, Galaxy lo completa con su valor por defecto al importar o al correr (p. ej., `perf` de STAR: `outBAMsortingBinsN = 50`). Por eso cada trabajo se controla con tres reglas: lo que fija el `.ga` (R-a), lo completado igual en toda la producción (R-b) y STAR y featureCounts contra sus trabajos de referencia (R-c) (D3).
- **Relanzar:** relanzar un trabajo dentro de la misma invocación (`rerun_remap_job_id`) dejó los pasos siguientes en pausa el 9/11; por eso la producción relanza con una invocación nueva de una sola corrida en el otro servidor (D1).
- **Fin de línea (2026-11-23):** caracteres invisibles que cierran cada línea de un texto. Linux: `\n` (LF); Windows: `\r\n` (CR LF). Un programa de Linux que lee un archivo de Windows ve un `\r` pegado al final de cada línea. Las listas de corridas se suben convirtiéndolas y se comprueban de vuelta.
- **API fetch de Galaxy:** la forma de subir datos por programa (`/api/tools/fetch`): por URL (el GTF, con `auto_decompress` para que lo descomprima) o pegando el texto (las listas, con `to_posix_lines`). Crea un trabajo de subida y un dataset en la historia, en el almacenamiento preferido de la historia.
- **Procedencia (`creating_job`):** cada dataset guarda qué trabajo lo creó, y cada trabajo sus entradas y salidas. Siguiendo esa cadena se encuentra de dónde vino un archivo (el log de la descarga de las reusadas) o todo lo que produjo una invocación (la purga).
- **Bloqueo (archivo `.lock`):** testigo que crea un proceso antes de escribir un archivo compartido y borra al terminar; otro proceso que lo encuentra espera. Evita que dos consolas (N1) se pisen en el registro.
- **Estado de una invocación (24/11):** `new` → `ready` → `scheduled` (todos los pasos programados) → `completed` (Galaxy 26: todos los trabajos terminaron). También `failed` y `cancelled`. Cada trabajo tiene su propio estado (`queued`, `running`, `ok`, `error`, `paused`…). El script tiene que reconocer el estado final de la versión de Galaxy en uso: el 23/11 esperaba `scheduled` y la invocación ya estaba `completed`.
- **Plazo máximo de un pedido (timeout, 24/11):** cuánto tiempo espera un programa la respuesta de un servidor antes de darse por vencido. Sin plazo (lo que hace BioBlend por defecto), si el servidor acepta la consulta y no contesta, el programa espera para siempre: eso colgó el piloto el 24/11. Con plazo de 300 s, pasados 300 s **sin recibir ningún dato** da un error (`ReadTimeout`); no es el tiempo total, así que una descarga larga que sigue llegando no se corta.
- **Por qué Ctrl+C no cortaba (24/11):** en Windows, Python atiende Ctrl+C recién cuando vuelve a ejecutar su propio código; mientras espera una respuesta de la red dentro del sistema, no se entera. Con plazo, se entera cuando vence la espera (hasta 300 s). Ctrl+Pausa (Ctrl+Break) usa otra señal y corta en el acto.
- **Consulta (GET) y pedido que crea algo (POST) (24/11):** una consulta solo lee (estado de una invocación, contenido de una historia); repetirla no cambia nada, así que es seguro reintentarla. Un POST crea algo (sube la lista, lanza la invocación); si la respuesta se pierde, no se sabe si se creó, y repetirlo puede crear dos (dos invocaciones con las mismas corridas). Por eso el script reintenta solo las consultas (P2) y, si falla un POST, se detiene y pide comprobar en Galaxy (P3). En informática a esta propiedad de "repetir no cambia el resultado" se la llama *idempotencia*.

- **Hueco entre dos nubes y corte (24/11, pregunta 11):** con los valores de un eje ordenados de menor a mayor, el hueco es la resta más grande entre dos valores consecutivos; el corte, su punto medio. Ejemplo: 4,1; 4,3; 4,4; 4,6; 11,8; 12,1; 12,5 → restas 0,2; 0,1; 0,2; **7,2**; 0,3; 0,4 → hueco entre 4,6 y 11,8, corte 8,2. Se busca entre los **normales** porque no tienen las alteraciones cromosómicas del tumor (pérdida del Y, XIST encendido), que rellenan el espacio entre las nubes. No usa el sexo registrado (se cuenta a cada lado, como control). Un SVM lineal haría algo parecido (recta con la franja vacía más ancha) pero necesita etiquetas, mezcla los dos ejes en una recta y su franja la definen 2–4 puntos.

---

## 17. DESeq2, edgeR QL y limma-voom en detalle (2026-12-08, pedido del usuario)

Contexto: el filtro de S (G) se hace hoy con DESeq2 pareado; el 08/12 se midió que su tiempo crece ~ (pares)^2,8 y se compara con edgeR QL y limma-voom (`--probar-alternativas`). Esta sección explica qué hace cada uno, paso por paso.

### 17.1 Lo común a los tres

- **Datos:** K_ij = conteo del gen i en la muestra j (n muestras = 2 × pares).
- **Diseño (el mismo en los tres):** `~ paciente + condición`. La matriz X tiene n filas y p columnas: intercepto, una columna por paciente (menos uno) y la columna de condición. TCGA, grupo de A1: n = 82, p = 42; CPTAC, grupo de A1: n ≈ 344, p ≈ 173.
- **Lo que se estima:** β_condición = log2FC dentro del par (el nivel de cada paciente lo absorben sus columnas).
- **Grados de libertad residuales:** n − p = pares − 1 (TCGA: 40). Es la información que queda, en cada gen, para estimar su variabilidad.
- **La pregunta (los tres):** ¿|log2FC| > 1? (prueba con umbral: `lfcThreshold` en DESeq2, `treat` en limma, `glmTreat` en edgeR), con BH y padj < 0,01.

### 17.2 El problema de fondo: media y varianza de un conteo

- Un conteo tiene dos fuentes de variación: el **azar del muestreo** de lecturas (Poisson: varianza = media) y la **variación biológica** entre personas.
- La binomial negativa las junta: **varianza = μ + α·μ²**. α es la **dispersión**; √α es el **coeficiente de variación biológico** (BCV).
  - Ejemplo con α = 0,1: media 100 → varianza 100 + 1000 = 1100 (CV 33 %; domina lo biológico); media 10 → varianza 10 + 10 = 20 (CV 45 %; pesa mucho el muestreo).
- Cada método resuelve de forma distinta cómo estimar esa variabilidad de cada gen. **Ahí está la diferencia de fondo y de costo.**

### 17.3 DESeq2 (Love, Huber y Anders, 2014)

1. **Normalización:** factor de tamaño s_j por mediana de los cocientes (§1).
2. **Modelo de cada gen:** K_ij ~ BN(μ_ij, α_i), con log(μ_ij) = log(s_j) + (X β_i)_j. Es un modelo lineal **generalizado** (GLM): lineal en la escala log, conteos en la escala original.
3. **Dispersión gen por gen (`estimateDispersionsGeneEst`, ~50 % del tiempo):** para cada gen busca el α que maximiza la verosimilitud **ajustada de Cox-Reid**: ℓ(α) − ½·log det(Xᵀ W X).
   - El término de Cox-Reid corrige que los β se estimaron con los mismos datos (la misma idea que dividir por n − p y no por n al calcular una varianza). Con 42 coeficientes y 82 muestras la corrección es grande, por eso importa.
   - **Por qué es caro:** cada valor de α que prueba exige reajustar los β del gen (iterativo: IRLS) y calcular el determinante de una matriz p × p con pesos W propios del gen. Prueba muchos α por gen (búsqueda en una línea), y lo hace para 18 360 genes.
4. **Tendencia (`estimateDispersionsFit`, < 1 %):** ajusta α(μ) = a₁/μ + a₀ entre genes.
5. **Contracción (`estimateDispersionsMAP`, ~31 %):** combina el α de cada gen con la tendencia (a priori log-normal centrada en la tendencia) y busca el máximo a posteriori; **otra vez** iterativo y con Cox-Reid, gen por gen. Los genes con dispersión muy por encima de la tendencia conservan su valor propio.
6. **Coeficientes y prueba (`nbinomWaldTest`, ~19 %):** reajusta los β con el α final (IRLS, gen por gen) y calcula el error estándar de β_condición. Con `lfcThreshold = 1` y `greaterAbs`, el estadístico es, en esencia, (|β| − 1)/EE, con p de la normal.
7. **`results()`:** BH; además, el filtrado independiente (descarta genes de conteo muy bajo antes del BH; optimizado por defecto para 0,1) y la distancia de Cook (no se activa en nuestro diseño: cada muestra es única en X).
- **Resumen del costo:** tres búsquedas iterativas por gen, cada una con matrices p × p y pesos propios del gen → no se reutiliza nada entre genes → con p = pares, ~ pares^2,8.

### 17.4 edgeR con cuasi-verosimilitud (QL) (Robinson et al. 2010; Lun, Chen y Smyth 2016)

1. **Normalización TMM:** compara cada muestra con una de referencia usando los log-cocientes (M) de los genes, recorta los extremos (los genes que cambian mucho o se expresan muy poco) y promedia; el factor corrige el tamaño de biblioteca. Distinto cálculo, mismo objetivo que la mediana de los cocientes.
2. **Mismo modelo BN** que DESeq2.
3. **Dispersión (`estimateDisp`):** también con la verosimilitud ajustada de Cox-Reid, pero **evaluada en una grilla fija de valores de α para todos los genes a la vez** e interpolada; con eso estima una dispersión común, una tendencia y una por gen (contraída hacia la tendencia por verosimilitud ponderada). Evaluar en una grilla común es mucho más barato que buscar α gen por gen.
4. **Ajuste QL (`glmQLFit`):** ajusta el GLM de cada gen con la dispersión de la **tendencia** (no busca un α propio) y, encima, estima un **factor de cuasi-dispersión** Φ_i a partir de la desviación residual del gen; esos Φ_i se **contraen entre genes con Bayes empírico** (como limma, 17.5).
5. **Prueba (`glmTreat`, lfc = 1):** con F de cuasi-verosimilitud; el F tiene en cuenta que la variabilidad se estimó (no la trata como conocida), lo que da un control del error más conservador que el Wald.
- **Costo:** un ajuste por gen con α fijo y evaluaciones en grilla, en código compilado: debería quedar entre DESeq2 y limma.

### 17.5 limma-voom (Law, Chen, Shi y Smyth 2014; limma: Smyth 2004)

1. **Normalización TMM** (la de edgeR) y paso a **log-CPM:** y_ij = log₂((K_ij + 0,5) / (N_j + 1) × 10⁶), con N_j = tamaño de biblioteca efectivo. Desde acá los datos son **continuos**.
2. **La relación media-varianza, una sola vez (lo que hace "voom"):**
   - ajusta a cada gen un modelo lineal **sin pesos** (como la matriz X es la misma para todos los genes, la descomposición de X se calcula **una vez**);
   - para cada gen toma la raíz de su desvío residual y su expresión media, y ajusta una curva suave (lowess) **entre todos los genes**;
   - de esa curva sale, para **cada observación**, cuánta varianza se espera según su conteo ajustado → **peso** = 1 / varianza esperada. Las observaciones con pocas lecturas (más ruidosas) pesan menos.
3. **Modelo lineal con pesos (`lmFit`):** mínimos cuadrados ponderados por gen. **Solución exacta en un paso**, sin iteraciones ni búsqueda.
4. **Bayes empírico (`eBayes`/`treat`):** la varianza de cada gen s_i² se **modera** hacia una varianza común s₀² estimada de todos los genes: s̃_i² = (d₀·s₀² + d·s_i²) / (d₀ + d), con d = grados de libertad residuales del gen y d₀ = "grados de libertad previos" (cuánto pesa la varianza común).
   - Ejemplo inventado: d = 40 (TCGA), s_i² = 0,5, s₀² = 0,2, d₀ = 4 → s̃² = (0,8 + 20)/44 = **0,473**: con 40 grados de libertad la moderación casi no cambia nada. Con 3 réplicas (d = 2) cambiaría mucho. **Con nuestros tamaños, la ventaja de cualquier "contracción" (la de DESeq2 también) es chica: cada gen tiene información de sobra.**
5. **Prueba (`treat`, lfc = 1):** t moderado para |β| > 1, con d₀ + d grados de libertad; BH.
- **Costo:** álgebra lineal directa; segundos aun con CPTAC.

### 17.6 Comparación

| | DESeq2 | edgeR QL | limma-voom |
|---|---|---|---|
| Escala | conteos | conteos | log-CPM (continua) |
| Distribución | binomial negativa | binomial negativa + cuasi-verosimilitud | normal con pesos |
| Normalización | mediana de los cocientes | TMM | TMM |
| Variabilidad del gen | α propio (búsqueda con Cox-Reid), contraído a la tendencia | α de la tendencia + Φ propio contraído (Bayes empírico) | curva media-varianza común + varianza propia moderada (Bayes empírico) |
| Ajuste por gen | iterativo (3 veces) | iterativo (1 vez, α fijo) | exacto (1 paso) |
| Prueba con umbral | Wald con `lfcThreshold` | F QL con `glmTreat` | t moderado con `treat` |
| Fuerte con | pocas réplicas, conteos bajos | pocas réplicas, control del error | diseños complejos, muchas muestras, rapidez |
| Costo con muchos pacientes | muy alto (~pares^2,8) | intermedio (a medir) | bajo |

### 17.7 Qué significa para el TFM

- Con 41–215 pares, las tres estimaciones de variabilidad se apoyan sobre todo en los datos de cada gen (muchos grados de libertad), así que se espera que coincidan en los genes con cambios claros; las diferencias, en los genes cerca del umbral.
- Lo decide la medición (`--probar-alternativas`: Jaccard de G, correlación del estadístico, top 200) y la bibliografía (punto pendiente del diseño, 08/12).
- Referencias (por verificar en la tabla de respaldo): Love, Huber y Anders 2014 (Genome Biol 15:550); Robinson, McCarthy y Smyth 2010 (Bioinformatics 26:139); Lun, Chen y Smyth 2016 (Methods Mol Biol 1418:391); Law et al. 2014 (Genome Biol 15:R29); Smyth 2004 (Stat Appl Genet Mol Biol 3:3); McCarthy y Smyth 2009 (Bioinformatics 25:765, TREAT); Li et al. 2022 (Genome Biol 23:79).

### 17.8 limma-voom frente a DESeq2, paso a paso (2026-12-08, 20:29, pregunta del usuario)

**Corrección al resumen de DESeq2:** la "recta" es una **curva** (α(μ) = a₁/μ + a₀) y la dispersión final de cada gen **no es la de la curva**: es un compromiso entre la del gen y la de la curva (contracción), más cerca de la curva cuanto menos información tiene el gen.

**limma-voom:**
1. **Escala log:** TMM y log-CPM. Desde acá cada valor es un número continuo; un cambio de 2 a 4 pesa igual que uno de 2000 a 4000 (los dos son log2FC = 1).
2. **Un ajuste rápido sin pesos para cada gen:** la matriz del diseño es la misma para todos los genes, así que la proyección se calcula una vez y se aplica a todos. De ahí sale, por gen, el desvío residual s_g y su expresión media.
3. **La curva de voom (el equivalente de la curva de DESeq2):** se grafica √s_g contra la expresión media de todos los genes y se ajusta una curva suave (lowess). Los genes de pocas lecturas tienen más ruido en escala log (por el azar de contar pocas lecturas); la curva lo describe.
4. **Para qué se usa la curva (la diferencia clave):** en DESeq2, la curva corrige la **dispersión de cada gen**. En voom, la curva da un **peso a cada observación** (cada gen en cada muestra): con el valor ajustado de esa observación se lee en la curva cuánta varianza se espera, y el peso es 1/varianza. Una observación con pocas lecturas (por ejemplo, el normal de un paciente con un gen casi apagado) pesa poco.
5. **Modelo lineal con esos pesos:** mínimos cuadrados ponderados por gen, con solución exacta (sin iterar). Da el log2FC y la varianza residual del gen, s_g².
6. **Bayes empírico (el equivalente de la contracción de DESeq2):** la varianza del gen se acerca a una varianza común de todos los genes: s̃² = (d₀·s₀² + d·s_g²)/(d₀ + d). En DESeq2 se contrae la **dispersión** hacia la curva; en limma se contrae la **varianza residual** hacia un valor común. Los dos "toman prestada" información de los demás genes.
7. **Prueba:** t moderado (con d₀ + d grados de libertad, que tiene en cuenta que la varianza se estimó) con `treat` para |log2FC| > 1. DESeq2 usa un Wald con la normal.

**Por qué pueden discrepar en genes concretos: el promedio de los cambios por par.** limma promedia los cambios en escala log de cada par (con pesos); su varianza refleja qué tan **parecidos** son entre pares. Ejemplo inventado, 5 pares, cambio log2 por par:
- gen A: 2,1; 1,9; 2,0; 2,2; 1,8 → media 2,0, desvío 0,16 → t para |log2FC| > 1 ≈ **14**: pasa.
- gen B: 0,2; 0,1; 6,0; 5,5; 0,3 → media 2,42, desvío 3,05 → t ≈ **1,0**: no pasa (el cambio está en 2 de 5 pacientes).

Para B, un modelo de conteos puede dar un log2FC grande y bastante seguro si los dos pares con cambio enorme tienen muchas lecturas (en la escala de conteos pesan más). Eso es lo que mide la prueba de consistencia (PA3/PA4): si los genes que solo declara DESeq2 se parecen a A o a B.

### 17.9 Los pasos 2 y 3 de voom en detalle (2026-12-08, 20:37, pedido del usuario)

**Paso 2. Ajuste sin pesos de cada gen.**
1. Para cada gen g, los datos son un vector y_g con un log-CPM por muestra (82 valores en un grupo de A1 de TCGA). El modelo es y_g = X·β_g + error, con la misma matriz X (diseño `~ paciente + condición`) para todos los genes.
2. Mínimos cuadrados: β̂_g = (XᵀX)⁻¹Xᵀ·y_g. La parte (XᵀX)⁻¹Xᵀ **depende solo del diseño**, no del gen: se calcula **una vez**, y después cada gen es una multiplicación (en la práctica, todos los genes juntos en un solo producto de matrices). Esta es la razón principal de que limma sea rápido: DESeq2 no puede hacerlo porque cada gen tiene sus propios pesos y su propia dispersión.
3. Residuos: r_g = y_g − X·β̂_g. Varianza residual: s_g² = Σ r² / (n − p), con n − p = pares − 1 (40 en TCGA).
4. **Qué mide s_g en nuestro diseño pareado:** con `~ paciente + condición`, el residuo de cada muestra es ± la mitad de cuánto se aparta el cambio de su par (d_i = tumor − normal) del cambio promedio d̄. Haciendo la cuenta: **s_g² = varianza de los d_i / 2**. O sea, s_g mide **qué tan distinto es el cambio de un paciente a otro**. En el ejemplo de 17.8: gen A (cambios 2,1 … 1,8) → s_g² = 0,026/2 = 0,013; gen B (0,2 … 0,3) → s_g² = 9,3/2 = 4,65.
5. Expresión media de cada gen: el promedio de su log-CPM, pasado a escala de conteos (se le suma el log2 del tamaño de biblioteca típico): "cuántas lecturas tiene, en promedio, en log2".

**Paso 3. La curva.**
1. Cada gen es un punto: eje x = expresión media (log2 de conteos); eje y = √s_g (raíz del desvío; la raíz suaviza la relación y hace más estable el ajuste).
2. Forma esperada: **baja y después se aplana.** En escala log, el ruido de contar lecturas (Poisson) tiene desvío ≈ 1/(ln 2·√μ): grande con pocas lecturas y casi nulo con muchas. Encima está la variación biológica entre personas, que no depende de μ. Ejemplo calculado (Claude, fuera de los scripts), con variación biológica de 30 % (≈ 0,43 en log2):

   | Lecturas medias (μ) | Desvío por conteo | Desvío total | √desvío (eje y) | Peso = 1/varianza |
   |---|---|---|---|---|
   | 10 | 0,456 | 0,629 | 0,793 | 2,5 |
   | 100 | 0,144 | 0,456 | 0,675 | 4,8 |
   | 1 000 | 0,046 | 0,435 | 0,660 | 5,3 |
   | 10 000 | 0,014 | 0,433 | 0,658 | 5,3 |

   Con pocas lecturas manda el ruido del conteo; con muchas, el piso es la variación biológica.
3. Ajuste de la curva: **lowess** (regresión local): para cada punto del eje x se ajusta una recta usando solo los genes vecinos, con más peso a los más cercanos; uniendo esas rectas queda una curva suave f(x) sin suponer una fórmula. (DESeq2, en cambio, impone la forma α = a₁/μ + a₀.)
4. **De la curva a los pesos (paso 4):** para cada observación (gen g en la muestra j) se toma su valor **ajustado** por el modelo del paso 2, se pasa a conteo, se lee en la curva el √desvío esperado, se eleva a la cuarta para tener la varianza y el peso es 1/varianza. En la tabla: una observación con ~10 lecturas pesa 2,5 y una con ~1 000 pesa 5,3 (la mitad de confianza para la primera).
5. Se usa el valor **ajustado** y no el observado para que una observación extrema no se dé a sí misma un peso alto o bajo.
