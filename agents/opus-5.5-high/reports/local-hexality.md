# ¿Tiene algún contenido de a2cubed hexalidad del protón en un punto D = 0?

`opus-5.5-high`, tarea hexality, 24 de diciembre de 2026. IDs R6980 a R6989, solo propuestas. Base 8aba3cf6.

# Criterio de aceptación, escrito antes de calcular

**Entrada.** Los 78 contenidos con la torsión de `a2cubed_proton_scan.jsonl` (diferencia 0). Etiquetas exactas de `a2cubed_proton_sym.py`: grupo G0 = Z^r x finito, W dentro. Controles: 28 y 51 (no deben tenerla) y 18
(a2cubed-16-18: cargas sí; D = 0 deja dos U(1)).

**Simetría buscada.** Cargas en R/Z, módulo hipercarga; w = carga de W, m = carga de H_u H_d, x = carga de L H_u, t = carga de QQQL.
1. Igual para las tres familias: con mezcla medida en quarks y en neutrinos, una simetría abeliana exacta no puede distinguirlas.
2. *Conservada* quiere decir w = 0 (la masa del gravitino rompe las R-simetrías) y m = 0 (hace falta μ). Se comprobará si entonces solo queda la hexalidad (x = 1/2, t = 1/3 o 2/3).
3. Clase aparte, no equivalente: R-simetrías de orden 6 (w distinto de 0) que prohíben los seis operadores y permiten L L H_u H_u. Se buscan y se informan como «rota por la masa del gravitino».

**Pasa el punto 2** si existe un carácter de G0 de orden 6 con:
- (a) recuento neto de cargas en cada tipo de campo: tres familias iguales y cero en lo demás (o sea, todos los pares extra pueden tener masa); Yukawas (3, 3, 3); los seis operadores prohibidos; L L H_u H_u permitido;
- (b) D = 0 exacto (racionales) con Fayet-Iliopoulos usando solo neutros invariantes;
- (c) ningún U(1) ni raíz sin romper fuera del Modelo Estándar. Si queda grupo, se dice cuál: *pasa con grupo oculto* solo si ni las tres familias ni los Higgs lo sienten; si lo sienten, *no pasa*.

**Negativos.** Barrido completo de caracteres de orden 2 y 3 y de todos sus productos. Cada producto con cargas buenas que falle en D = 0 lleva un certificado entero: y con y·q >= 0 en todos los campos invariantes e
y·xi < 0, o, si D = 0 es posible, un y con y·xi = 0 que obliga a valer cero a ciertos campos y el rango exacto de los demás. Solo Cartan: eso basta para un «no», no para un «sí».
Un «no» vale para esta torsión y con todos los pares extra masivos. Para cada contenido, la causa: cargas (falta la trialidad, la paridad o el producto) o D = 0.

**Puntos 3 y 4**, solo para los que pasen y no sean 51, 27, 16, 18 ni 28: masas y rangos con H_d separado por su carga y rangos exactos o con tolerancia dicha, una sola familia up pesada a orden cúbico, orden de mu, y
fuerzas a un lazo con fallo <= 0,5 y el mínimo de masas elegidas, m_S de 1e3 a 1e12 GeV, vevs en 1/sqrt(alpha').
