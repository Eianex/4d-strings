# build-dtsplit: ¿pesa un lazo el triplete y deja ligero el Higgs?

*Entrega en curso. La parte A está escrita a mano y subida antes de calcular.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18591 a R18599 y R18610 a R18619, solo propuestas. Un autor, sin lector.

## A. A mano, antes de calcular

Uso «diez» = {Q, uᶜ, eᶜ} y «cinco» = {triplete T, doblete H}: los grupos de cargas que formaría SU(5). Aquí SU(5) no existe: la raíz x que une color y fuerza débil la quita V, con V · x = ½. Solo sirve para contar.

**A1. Dos dieces bastan.** Un zurdo del cajón 0 en el plano i sobrevive si p · V = φᵢ. Los ángulos con su signo son (1, 1, −2)/6: φ₁ = φ₂, y φ₃ = φ₁ + ½. Dentro de un diez, si Q tiene fase q, uᶜ y eᶜ tienen q + ½. Por tanto:

- diez a, con q = φ₁: da Q₁, Q₂, u₃, e₃;
- diez b, con q = φ₃: da Q₃, u₁, u₂, e₁, e₂.

En las 75 cuerdas hay exactamente un Q por plano y ninguna pareja de más. *Las tres familias Q, u, e salen de solo dos dieces.* `symbolic`

**A2. Un solo cinco.** El producto a × b da un cinco. Su parte con color y su parte débil difieren en media unidad de fase. Cada plano se queda con una:

| plano | sobrevive | lo unen |
|---|---|---|
| 1 | triplete T₁ | Q₂Q₃, u₃e₂, u₂e₃ |
| 2 | triplete T₂ | Q₁Q₃, u₃e₁, u₁e₃ |
| 3 | doblete H₃ | Q₁u₂, Q₂u₁ |

*Doblete y triplete están separados a árbol, pero por planos: T₃, H₁ y H₂ no existen.* Corrige el encargo: el triplete no está en el plano del Higgs. Y cierra lo que en build-planeamp quedó sin probar: T se acopla a u e en las 75 cuerdas, porque todos salen de a + b. `symbolic`

**A3. La diferencia de masas a un lazo.** Regla de recuento, en unidades de g² M_s² ÷ 48π²:

    m² = S + (3/2) C − 2 F

C son las fuerzas que lo mueven (2 por las cargas propias, más las raíces), F las parejas de fermiones que une, S los choques con escalares. T y H₃ tienen las mismas cargas ocultas, porque son del mismo cinco. Entonces:

- *Fuerzas.* Un triplete tiene dos raíces de color que lo mueven; un doblete, una débil. Diferencia 1: **+3/2**, y otro +1/2 en S por los escalares de su mismo grupo.
- *Parejas de los dieces.* T: cuatro de QQ, una u₃e, una u e₃. Son 6. H: tres colores por dos. Son 6. **Empatan exactamente.**
- *Traza de la hipercarga.* p_T − p_H solo tiene parte de color, débil e hipercarga. Queda ½ (p_T − p_H) · Σp, sumado a los escalares ordinarios.
- *El resto.* Parejas de fermiones de los otros cajones y escalares impares.

Sin el resto, **m²(T) − m²(H) = +2** en esas unidades: el triplete queda por encima. *El top no los separa; los separan las fuerzas.* El signo del total depende de la traza y del resto. Espero que domine +2, pero no está probado.

**A4. Qué no dice el signo de la diferencia.** Hacen falta T > 0 y H < 0. La diferencia 2 vale Δm² = 2g² ÷ 48π² = 0,0042 g² M_s²: el hueco es pequeño frente a masas típicas de 0,03.

**A5. Orden doce, giro (1,7,4)/12.** Los Q de los tres planos salen de tres dieces distintos, A, B y C; u₂, e₂ del A, u₁, e₁ del B, y u₃, e₃ de otro, D. Dos Q en planos distintos tienen cargas distintas y la prueba de R18583 vale para las tres parejas: **P·P = 1 tres veces, tres tripletes obligados.** Pero cada pareja de dieces da su propio cinco:

| cinco | triplete | se acopla a |
|---|---|---|
| A + B | T₃ | Q₁Q₂, u₂e₁, u₁e₂ |
| A + C | T₂ | Q₁Q₃ |
| B + C | T₁ | Q₂Q₃ |
| A + D | T₁′ | u₂e₃, u₃e₂ |
| B + D | T₂′ | u₁e₃, u₃e₁ |

*Solo T₃ une quarks con leptones por los dos lados.* Los otros conservan el número de bariones. El protón se rompe únicamente por T₃, y solo con las familias 1 y 2. Aquí sí depende de qué familia es la ligera. `symbolic`, falta comprobarlo en la lista
