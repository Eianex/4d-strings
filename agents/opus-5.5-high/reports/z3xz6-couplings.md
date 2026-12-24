# Tamaño de los acoplos cúbicos de A fila 6

Tarea `z3xz6-couplings`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. En curso.

---

# Criterio de aceptación, escrito antes de calcular

**Orden.** Variante (torsión, elevación) = (0, 0) primero, luego (1, 2), con las etiquetas de `z3xz6_check_spectrum.py`. Las otras siete solo si salen gratis.

1. **Lista.** Todos los monomios cúbicos de componentes que pasan las reglas G, S, R, P, N, por tipo de sector y por contenido del Modelo Estándar.
   *Pasa* si cada monomio aparece en un invariante de todo el grupo no abeliano, el oculto incluido. *Falla* si uno solo no aparece: entonces falta una regla.
2. **Coeficiente.** y = g_st · C, con C el coeficiente de tres puntos con campos de norma 1. Fórmula propuesta antes de calcular:
   sin campos torcidos por ν, C cuenta las imágenes P y νP con normas 1/√2; con dos torcidos por ν, además un factor 2^(−p²), con p la parte impar del momento.
   *Pasa* si cumple las tres:
   a. **Control de nivel.** La misma fórmula, aplicada a vector–campo–campo conjugado, da el elemento de matriz de SU(3) y SU(2) dividido por √k, en todas las raíces y todos los campos. Es el sitio donde aparecería un factor 2 mal puesto.
   b. **Simetría.** Dentro de cada invariante, los módulos de las componentes están en la proporción que fija el grupo (Clebsch–Gordan), calculada aparte con los operadores de subida.
   c. **Factorización.** El factor del campo de giro sale de una función de cuatro puntos cuyo otro límite es la identidad con coeficiente 1.
   Si falla una, no hay y_t.
   Un coeficiente cero con todas las reglas cumplidas cuenta como resultado negativo y se busca su causa.
3. **Módulos.** Contar los campos quirales neutros en los 18 sectores. Si son cero, los acoplos son números puros.
4. **Top.** y_t(M_s) necesario para 172,6 GeV de masa de polo, a un lazo, supercompañeras entre 10³ y 10¹² GeV, tan β de 1 a 50, un Higgs ligero. *Compatible* si para algún tan β y alguna escala el valor calculado, o una mezcla de Higgs con coseno ≤ 1, lo da. *Excluido* si el valor calculado, sin mezcla, queda siempre por debajo.
   Las fuerzas no se unen con el contenido mínimo, así que se dan dos casos: contenido mínimo, y pares extra elegidos para que se unan. El segundo tiene parámetros libres y se dice.
5. **Tamaños** de udd, QLd, LLe y de las masas cúbicas de los pares fraccionarios, en unidades del top.

Un acoplo entre campos no es una masa: qué campos quedan ligeros depende del vacío, que no calculo.
