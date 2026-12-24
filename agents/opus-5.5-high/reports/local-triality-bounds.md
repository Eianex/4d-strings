# 9096D4D703C8 y C14C91A0588D con trialidad bariónica: ¿cabe todo en un solo conjunto de vevs?

`opus-5.5-high`, tarea triality-bounds, 2026-12-24. En curso. IDs R7300 a R7309, solo propuestas.

---

# Criterio de aceptación, escrito antes de calcular

**Palabras.** «Vev» es el valor de un campo en el vacío. «Conjunto», los campos neutros encendidos. «Orden k», un término con k vevs. H_u y H_d, los dos Higgs; μ, su término de masa. «Todo encendido», todos los campos neutros que la trialidad deja invariantes, a la vez.
F = 0 y D = 0 son las dos condiciones para que el vacío no tenga energía. «Trialidad bariónica» es la simetría Z₃ que prohíbe la desintegración del protón y permite neutrinos de Majorana.

**Leído antes de escribirlo.** El techo de `a2cubed-alist-walk` @ a6fda64d (una sola autoría), con todo encendido y solo la trialidad con 0 singletes cargados de más:
- **C14C91A0588D**, 14 caracteres, hasta 6 vevs: si el H_u ligero es el del top, queda un par L sin masa. En 2 de los 14 falta además un par d.
- **9096D4D703C8**, 12 caracteres, hasta 8 vevs: en 4 los quarks up se quedan en rango 2; en 4 falta un par L si el H_u es el del top, y down y leptones se quedan en rango 2; los otros 6 son peores.

Es decir: hasta esos órdenes ya está contestado que no, sin mirar F ni D. Lo uso como control y no lo presento como hallazgo. **Lo nuevo aquí** es (i) otro programa para esas cotas, (ii) órdenes más altos y «a cualquier orden», y (iii) D = 0, F = 0 y μ en el mismo conjunto.

**Entrada.** Los dos contenidos de `a2cubed_wide.json` @ 294ba129, con su torsión. Reglas, programa entero y condición de F de `local-protected-two` @ f50c1ed9; `wide_proton_exact.py` de `local-wide-proton` @ c8b07746.
En los dos contenidos la hipercarga toca raíces ocultas: los vectores rotos con carga del electrón se comen pares e. Esos pares se restan de los pedidos (el programa de protected-two no lo hacía, porque en B8CDD4279DA2 no hay ninguno).

**Qué se pide a un conjunto**, todo a la vez:
1. conserva la trialidad, y D = 0 con el término de Fayet–Iliopoulos;
2. todo par extra con masa, menos los comidos y un par H_u H_d;
3. matrices up, down y leptones de rango 3;
4. el H_u ligero contiene un H_u con acoplo cúbico Q u H_u, y los Q y u ligeros contienen los de ese acoplo. Es la lectura con **mezclas**: el vector ligero tiene esa componente distinta de cero, y entonces su fila sobra en la matriz de masas. No supone una sola componente;
5. **condición necesaria de F = 0:** ninguna ecuación F de un campo neutro invariante, encendido o apagado, tiene exactamente un término encendido. W hasta grado 8.

**Órdenes.** Masas y Yukawas hasta orden K = 6, 7 y 8, con W hasta grado 8. Si algo solo falla por el orden, se busca con todo encendido el primer orden que lo permite, hasta 10 si cabe en memoria.
«A cualquier orden» usa solo cargas, momento H y simetría: si una entrada no puede existir con ningún número de vevs, no existe.

**Tres lecturas de μ:** permitido (entonces la ligereza del Higgs es una cantidad elegida más); prohibido con menos de M vevs, M = 4, 6 y 8; prohibido a todo orden con un vector de cargas por cada L que la simetría permita.

**Qué cuenta como cada respuesta.**
- **Imposible, exacto:** sale de aritmética entera. O faltan entradas con todo encendido (emparejamiento máximo menor que el pedido), o un árbol de búsqueda completo sobre campos encendidos y apagados no deja ninguna rama. No depende de D = 0 ni de coeficientes.
- **Imposible, numérico:** solo lo dice el programa entero en coma flotante (HiGHS). Se marca así siempre.
- **Abierto:** se acaba el tiempo o la memoria. No decide nada.
- **Encontrado:** hay un conjunto y se vuelve a evaluar con rangos numéricos y D = 0 con **todos** los generadores ocultos. Es candidato, no vacío: F = 0 no se resuelve aquí.

Todas las cotas suponen coeficientes no nulos y sin cancelaciones exactas, una torsión, y varias componentes de un mismo multiplete permitidas. Un rango pedido exige un emparejamiento completo de entradas; el recíproco se comprueba al evaluar.

**Clases.** Todos los caracteres de orden 3 con trialidad, tres familias iguales y D = 0, agrupados por reflexiones ocultas. Se calcula un representante por clase y se comprueba que el número de caracteres por clase coincide con el del techo citado.

**Control, antes de nada.** En B8CDD4279DA2 con B + L − 2Y (punto 2 de `scan_slow`): (a) sin F, todo a la vez es posible; (b) con F y W hasta grado 8, el segundo par Q es imposible hasta orden 7 y posible a 8; (c) masas ≤ 7 (Q ≤ 8) y Yukawas ≤ 7 juntos, imposible. Si algo no sale, paro.

**Para un conjunto encontrado:** grupo que queda; D = 0 con todos los generadores y el signo de Fayet–Iliopoulos; primer orden de Q L d, L L e, L H_u, L H_u N y N N; intercambio de tripletes; fuerzas a un lazo con masas naturales, 1/√α′ = 1,22·10¹⁸ GeV·g_st por vev y ε contado como cantidad elegida. Se publica como archivo.

**Veredicto por contenido.** *Existe* si un conjunto cumple 1 a 5 con μ permitido (y se dice hasta qué M aguanta sin μ). *No existe hasta orden K* si todas las clases son imposibles, diciendo en cada una si es exacto o numérico. *Abierto* en otro caso.

**Fuera:** resolver F = 0 y pasear (a2cubed-alist-walk), umbrales, dos lazos y grupos ocultos (alist-hidden), hexalidad (wide-hexality), B + L − 2Y y cualquier otro contenido.
