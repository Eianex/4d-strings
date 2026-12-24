# Los modelos de tres familias N = 1 en las redes de dot: ¿pueden dar las tres fuerzas?

Tarea `dot-three-vacua`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Parte de `local-dot-bridge` c665f5a7.
Identificadores propuestos: R6430 a R6439.

## Criterio de aceptación (escrito y subido antes de calcular)

**Seis casos:** golay (k₃, k₂) = (2, 1) con k_Y = 13/3 y 5/3; 1010 (1, 2) con 14/3 y 8/3; 0110 (1, 1) con 17/3 y 8/3.

**Un caso sobrevive** solo si las tres constantes salen con un error de como mucho 0,5 en cada 1/α a un lazo **y** de
como mucho 1 a dos lazos. Si no, queda cerrado para umbrales de cuerda nulos, y se da el error mínimo.

1. Datos en M_Z: 1/α₃ = 1/0,118; 1/α = 127,95; sen²θ = 0,2312. El error es el mayor de |1/α_i(M_s) − k_i/α_st|.
2. M_s = 5,27·10¹⁷ GeV · g_st, con g_st² = 4π α_st. Se recorre 1/α_st desde 1 (permisivo); se dice aparte qué queda
   con 1/α_st ≥ 5 y se comprueba que ninguna constante diverge por debajo de M_s.
3. Extras: solo los del espectro real, con sus cargas reales, y una masa libre por tipo entre 1 TeV y M_s. Una de las
   parejas de dobletes es el par de Higgs. Compañeras supersimétricas: una masa por tipo entre 1 TeV y 10¹² GeV.
   Los vectores sin masa con hipercarga reciben una masa entre 1 TeV y M_s y se comen su pareja quiral.
4. Tres niveles de exigencia: **A**, solo lo anterior. **B**, además color ≥ 2,5 TeV. **C**, además tripletes de carga
   normal ≥ 10¹⁶ GeV (protón) y carga fraccionaria ≥ 10¹² GeV (reliquias). El veredicto usa A; B y C se dan siempre.
5. Dos métodos por veredicto: programa lineal, y certificado dual comprobado con racionales o barrido explícito.
6. Se da el tamaño de la región permitida (holgura y fracción de asignaciones al azar), y el umbral de cuerda que
   cambiaría cada veredicto.
7. La fase 2 (vacío) solo se hace para los casos que sobrevivan. Si caen los seis, se para.
