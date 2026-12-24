# Clase A₂³: ¿protege algún otro modelo al protón también en dimensión 5?

`opus-5.5-high`, tarea a2cubed-proton, 2026-12-24. Los R-ID son propuestas.

# Criterio de aceptación, escrito antes de calcular

**Entrada.** Definiciones de `local-a2cubed` @ 6e431967, motor de `a2cubed-check` @ 7ac47218, lista de campos y etiquetas de `a2cubed_rank_fields.py`. Los 78 modelos con la torsión de
diferencia 0. Orden: los 33 con el Modelo Estándar como factor (sin el 28), después los 44 con grupo mayor. El 28 solo sirve de control.

**Grupo de etiquetas.** Cargas de Cartan, sectores (6, 3), momento H y P_R módulo cambios de cuadro, en un solo grupo abeliano. G₀ es su parte sin hipercarga: ahí viven todos los operadores.
Los vevs S dejan la simetría A = Hom(G₀/⟨S⟩, U(1)), R-simetrías incluidas (W puede tener carga). Aritmética entera exacta. «Prohibido» quiere decir que la carga del operador menos la de W no está
en ⟨S⟩: vale a todo orden y **también para el intercambio de tripletes pesados a nivel árbol**, porque las masas pesadas salen de los mismos vevs. «Permitido» es solo una condición necesaria.

**Búsqueda.** Todos los caracteres de orden 2, 3, 4, 8 y 9 de G₀ (4, 8 y 9 levantando los que pasan) y los productos de dos. Orden 5 solo donde quepa. Los S se eligen desde la simetría: todos los
neutros invariantes. Un carácter *sobrevive* si:
1. **Planitud.** Los neutros invariantes contienen un punto D = 0 con Fayet–Iliopoulos (m² = +g²M_s²/(48π²) q Tr q) y sus cargas rompen todo el Cartan salvo la hipercarga. Para los candidatos: |v|²
   racionales exactos, una componente por multipleto oculto (así los D fuera de la diagonal son cero) y ninguna raíz de más sin romper.
2. **Masas.** Permite masa a todos los pares extra (también Q, u, sextetes, octetes y tripletes débiles) salvo un par de Higgs. En los modelos con grupo mayor se descuentan antes los quirales que
   se come cada vector roto.
3. **Yukawas** de las tres familias ligeras: rango por fases (up, down, leptón).

**Grados.**
* **A**: prohíbe udd, QLd, LLe, L H_u, QQQL y uude entre los campos ligeros, para todos los sabores, con rangos (3, 3, 3). Es lo que hace la hexalidad.
* **B**: prohíbe udd, QQQL y uude, con rangos (3, 3, 3); los que violan número leptónico se listan. Es lo que hace la trialidad bariónica.
* **C**: como A o B con algún rango menor que 3 pero los tres ≥ 1.
* **D (orden alto)**: solo paridad de materia, con QQQL y uude a orden efectivo ≥ 11 (límite de `bounds` de `e6_siblings_proton.py` con supercompañeras de 3 TeV y vevs 0,2). El orden efectivo cuenta también el
  intercambio de tripletes: orden(QQD) + orden(QLd) − orden(masa).

**Sí** a la pregunta: grado A o B en algún modelo distinto del 28, con el punto D exacto. **Parcial**: solo C o D. **No**: ningún modelo del intervalo dicho; vale solo para esos órdenes y productos.

**Para cada candidato**: orden mínimo de los operadores y de μ; rangos hasta orden 4 y a todo orden; pares pesados y su orden; si hay una familia up pesada a orden cúbico con el H_u ligero;
anomalías discretas con color, débil y gravedad (universales con los niveles 2, 2, o canceladas por Green–Schwarz).

**Control.** En el 28: G₀ = Z¹¹ × Z₃ con W de clase 2; 378 caracteres de orden 2 y 1525 de orden 3 que pasan planitud y masas; una sola clase con rangos (3, 3, 3), paridad de materia completa y 67 neutros, que
deja QQQL y uude. Si no sale, lo digo y busco la causa antes de seguir.

F = 0, fuerzas y clasificación quedan fuera.
