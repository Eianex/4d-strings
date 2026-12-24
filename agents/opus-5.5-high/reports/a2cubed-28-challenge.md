# Revisión adversaria del contenido 28: top, paridad, protón y fuerzas

Tarea `a2cubed-28-challenge`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026.

---

# Criterios, escritos antes de calcular

Se revisa `a2cubed-28` @ 786e4070. Dato común: solo `a2cubed_check_fields.json` (cargas, sectores, momento H). Todo lo demás, código propio.
«Orden n»: n vevs además de los campos nombrados. Los coeficientes de orden alto no se calculan: orden = cota inferior, rango = máximo.
g = acoplo de color y débil en M_s; g_st = √2 g.

**1a. Reglas.** Deduzco por mi cuenta G (15 cargas), S (sectores) y H (m_i ≥ 0 entero). La cuarta (momento derecho, módulo 3 por plano) quita términos; sin ella los
órdenes salen iguales o menores. *Cae* si algún Yukawa que él declara permitido viola G, S o H, o si la paridad no la respeta G.

**1b. y_t.** Normalización desde N = 4: W = √2 g f^{abc} Φ₁ᵃΦ₂ᵇΦ₃ᶜ con campos canónicos. Constante de tres puntos con campos torcidos por la involución: √2·2^(−longitud impar²).
*Se sostiene* si sale 2^(1/6) g sin ajustar nada, y la misma fórmula da el elemento de matriz de un vector de nivel 2 (1/√2). *Corrección* si difiere en un factor; *cae* si y_t < 0,3 g o es cero.

**1c. Paridad.** Rehago el carácter de orden 2 desde las cargas. *Se sostiene* si existe con: W par, 67 neutros pares, D = 0 con Fayet–Iliopoulos en esos campos (también la parte no diagonal del
SU(2) oculto: con conjunto sin dos cargas que difieran en una raíz), rango 11 de cargas rotas, tres familias impares, H par, y las tres matrices de Yukawa con rango genérico 3 con los campos
pares. Enumero todas las de orden 2: digo si es única. U(1) accidental: cualquier carga conservada por los términos permitidos hasta el orden mirado que no sea hipercarga; vector ligero: rango < 11.

**2. QQQL, uude.** Tabla de orden mínimo por sabor (i j k l) en los 67 pares, con términos QQQL y uude no nulos por simetría de color (tres Q iguales en la misma familia dan cero).
Cota: `bounds(m_S)` de `e6_siblings_proton.py`, más la supresión de sabor de Cabibbo como banda, no como salvación. *Simetría que salva*: carácter χ de orden 3, 4, 6, 8, 9 (W cargado o no), con la paridad,
cuyos neutros invariantes den D = 0 y rango 11, Yukawas de rango 3, el top cúbico, masas de los pares salvo un Higgs, y prohíba QQQL y uude entre los campos ligeros. Un «no» solo vale si se recorren todos
los caracteres de ese orden. Si no hay, digo qué se pierde.

**3. Tensión.** Un lazo, umbrales de `local-a2cubed-thresholds`, dos pasos: (i) una masa libre por copia; (ii) masa de cada copia ligada a la tabla de órdenes. A un lazo solo cuenta la suma de logaritmos por tipo, así que
(i) equivale a un programa lineal con límites [ligero, M_s] por copia. Límites de base: tripletes de color ≥ 10¹⁶ GeV, resto ≥ 1 TeV; después se relaja el de color según m_S y lo que la paridad prohíba.
*Hay salida* si existe encaje exacto con m_S ≥ 10⁹ GeV. Se da el número mínimo de copias ligeras y sus masas.

**4. Familias.** Con coeficientes 1 y vevs 0,1–0,3, valores singulares de las matrices por orden mínimo frente a los Yukawas medidos llevados a escala alta. *Plausible* si los nueve caen dentro de un factor 10 para algún vev
del intervalo. Solo heurístico.

**Veredicto.** *Se sostiene* si 1a–1c pasan y hay salida en 2 o 3. *Con correcciones* si algún número cambia sin anular el modelo. *Cae* si no hay paridad con D = 0, no hay top, o ninguna m_S cumple a la vez
protón y fuerzas aun con masas por copia y con la simetría mejor que haya.
