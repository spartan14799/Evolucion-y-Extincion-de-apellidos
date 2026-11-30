# Grafo de una generación de la cadena de soportes, a partir de su transición exacta.
import PlutoUI: @htl

function grafo_soportes_wf(t, etiquetas, apellidos, formatear; origen=0, mostrar_multiples=true)
    estados = eachindex(t.estados)
    tamanos = length.(t.estados)
    niveles = maximum(tamanos)
    por_nivel = [findall(==(k), tamanos) for k in 1:niveles]
    x = zeros(Int, length(estados))
    y = 98 .+ 118 .* (niveles .- tamanos)
    # Los huecos entre nodos son carriles para las flechas que atraviesan ese nivel.
    carriles = map(por_nivel) do fila
        for (col, i) in pairs(fila)
            x[i] = round(Int, 106 + 814 * (col - 0.5) / length(fila))
        end
        [106; [(x[a]+x[b])÷2 for (a,b) in zip(fila, Iterators.drop(fila,1))]; 920]
    end
    aristas = [(i,j) for i in estados for j in estados if t.P[i,j] > 0]
    cambios = filter(p -> p[1] != p[2], aristas)
    salidas = [sort([j for (a,j) in cambios if a==i]; by=j -> (x[j],j)) for i in estados]
    entradas = [sort([i for (i,b) in cambios if b==j]; by=i -> (x[i],i)) for j in estados]
    function puerto(lista, estado)
        length(lista)==1 && return 0
        posicion = findfirst(==(estado), lista)
        return round(Int, -20 + 40*(posicion-1)/(length(lista)-1))
    end

    function camino(i, j)
        if i==j
            return "M $(x[i]+22) $(y[i]-15) C $(x[i]+30) $(y[i]-53) $(x[i]+75) $(y[i]-30) $(x[i]+41) $(y[i]-2)"
        end
        xi, yi = x[i]+puerto(salidas[i],j), y[i]+17
        xj, yj = x[j]+puerto(entradas[j],i), y[j]-18
        puntos = [(xi,yi)]
        for k in tamanos[i]-1:-1:tamanos[j]+1
            altura = y[first(por_nivel[k])]
            ideal = xi + (xj-xi) * (altura-yi)/(yj-yi)
            centro = carriles[k][argmin(abs.(carriles[k] .- ideal))]
            columna = centro + round(Int, clamp((ideal-centro)/4, -8, 8))
            push!(puntos, (columna,altura-28), (columna,altura+21))
        end
        push!(puntos, (xj,yj))
        trazo = IOBuffer()
        print(trazo, "M $xi $yi")
        for ((xa,ya),(xb,yb)) in zip(puntos, Iterators.drop(puntos,1))
            medio = (ya+yb)÷2
            print(trazo, " C $xa $medio $xb $medio $xb $yb")
        end
        return String(take!(trazo))
    end

    perdida(i,j) = tamanos[i]-tamanos[j]
    visibles = [(i,j) for (i,j) in aristas if (origen==0 || origen==i) && (mostrar_multiples || perdida(i,j)<=1)]
    # Dibujar las pérdidas simultáneas al fondo mantiene visibles las conexiones entre niveles contiguos.
    sort!(visibles; by=p -> -perdida(p...))
    tipos = ("bucle", "una", "varias")
    colores = ("#69596F", "#285F78", "#AB612A")
    marcas = map(tipos, colores) do tipo, color
        @htl("""
        <marker id=$("wfg-punta-"*tipo) viewBox="0 0 8 8" refX="8" refY="4"
                markerWidth="7" markerHeight="7" markerUnits="userSpaceOnUse" orient="auto">
          <path d="M 0 0 L 8 4 L 0 8 L 1.5 4 Z" fill=$(color)></path>
        </marker>
        """)
    end
    flechas = map(visibles) do (i,j)
        indice = 1 + min(2, perdida(i,j))
        tipo, color = tipos[indice], colores[indice]
        d = camino(i,j)
        @htl("""
        <g class=$("wfg-arista wfg-"*tipo) data-origen=$(etiquetas[i]) data-destino=$(etiquetas[j])>
          <title>$(etiquetas[i]) → $(etiquetas[j]) · P = $(formatear(t.P[i,j]))</title>
          <path class="wfg-trazo" d=$(d) fill="none" stroke=$(color) marker-end=$("url(#wfg-punta-"*tipo*")")></path>
          <path d=$(d) fill="none" stroke="transparent" stroke-width="8"></path>
        </g>
        """)
    end
    destinos = Set(j for (_,j) in visibles)
    nodos = map(estados) do i
        absorbente = i in t.absorbentes
        clase = absorbente ? "absorbente" : "transitorio"
        foco = i==origen ? " wfg-origen" : i in destinos ? "" : " wfg-inactivo"
        interior = absorbente ? @htl("""<rect x="-33" y="-11" width="66" height="22" rx="9" fill="none"></rect>""") : nothing
        apellido = absorbente ? @htl("""<text class="wfg-apellido" x="0" y="38">$(apellidos[only(t.estados[i])])</text>""") : nothing
        @htl("""
        <g class=$("wfg-nodo wfg-"*clase*foco) data-estado=$(etiquetas[i]) transform=$("translate($(x[i]) $(y[i]))")>
          <title>$(etiquetas[i]) · $(join(apellidos[t.estados[i]], ", ")) · $(clase)</title>
          <rect class="wfg-marco" x="-38" y="-16" width="76" height="32" rx="13"></rect>
          $(interior)<text class="wfg-etiqueta" x="0" y="5.5">$(etiquetas[i])</text>$(apellido)
        </g>
        """)
    end
    rotulos = map(eachindex(por_nivel)) do k
        nombre = k==1 ? "1 apellido" : "$k apellidos"
        altura = y[first(por_nivel[k])] + 5
        @htl("""<text class="wfg-nivel" x="15" y=$(altura)>$(nombre)</text>""")
    end
    pie = maximum(y) + 69
    vista = origen==0 ? "Todos los orígenes" : "Salidas de "*etiquetas[origen]
    return @htl("""
    <svg xmlns="http://www.w3.org/2000/svg" width="960" height=$(pie+17) viewBox=$("0 0 960 $(pie+17)")
         role="img" aria-labelledby="wfg-titulo wfg-descripcion" class="wf-grafo-soportes">
      <title id="wfg-titulo">Grafo de la cadena reducida de Wright–Fisher · $(vista)</title>
      <desc id="wfg-descripcion">Cada nodo contiene los apellidos presentes. Las flechas apuntan al soporte de la generación siguiente. Los bucles indican permanencia y el doble borde indica fijación.</desc>
      <style>
        .wf-grafo-soportes { background: white; font-family: system-ui, sans-serif; }
        .wf-grafo-soportes text { fill: #213641; }
        .wf-grafo-soportes .wfg-trazo { stroke-width: 1.75; }
        .wf-grafo-soportes .wfg-varias .wfg-trazo { stroke-width: 1.4; stroke-dasharray: 5 4; }
        .wf-grafo-soportes .wfg-arista:hover .wfg-trazo { stroke-width: 3; }
        .wf-grafo-soportes .wfg-nodo { text-anchor: middle; }
        .wf-grafo-soportes .wfg-nodo rect { stroke: #36627A; }
        .wf-grafo-soportes .wfg-marco { fill: #EFF6FA; stroke-width: 1.7; }
        .wf-grafo-soportes .wfg-absorbente rect { stroke: #27705B; }
        .wf-grafo-soportes .wfg-absorbente .wfg-marco { fill: #E8F5ED; }
        .wf-grafo-soportes .wfg-inactivo rect { stroke: #B7C2C8; }
        .wf-grafo-soportes .wfg-inactivo .wfg-marco { fill: #F6F8F9; }
        .wf-grafo-soportes .wfg-inactivo text { fill: #65747D; }
        .wf-grafo-soportes .wfg-origen .wfg-marco { stroke-width: 3.5; }
        .wf-grafo-soportes .wfg-etiqueta { font-size: 16px; font-weight: 650; }
        .wf-grafo-soportes .wfg-apellido, .wf-grafo-soportes .wfg-nivel { font-size: 14px; }
        .wf-grafo-soportes .wfg-nivel { font-weight: 600; }
      </style>
      <defs>$(marcas)</defs>
      <rect x="0" y="0" width="960" height=$(pie+17) fill="white"></rect>
      <g font-size="14" aria-hidden="true">
        <path d="M 16 31 C 7 13 43 10 38 28" fill="none" stroke=$(colores[1]) stroke-width="1.8" marker-end="url(#wfg-punta-bucle)"></path>
        <text x="52" y="31">Permanencia</text>
        <path d="M 204 26 h 36" stroke=$(colores[2]) stroke-width="2" marker-end="url(#wfg-punta-una)"></path>
        <text x="248" y="31">Pierde un apellido</text>
        <path d="M 438 26 h 36" stroke=$(colores[3]) stroke-width="1.6" stroke-dasharray="5 4" marker-end="url(#wfg-punta-varias)"></path>
        <text x="482" y="31">Pierde varios apellidos</text>
        <rect x="714" y="16" width="35" height="20" rx="8" fill="#E8F5ED" stroke="#27705B"></rect>
        <rect x="718" y="20" width="27" height="12" rx="5" fill="none" stroke="#27705B"></rect>
        <text x="758" y="31">Estado absorbente</text>
      </g>
      <path d="M 15 48 H 944" stroke="#DCE4E7"></path>
      $(rotulos)$(flechas)$(nodos)
      <text x="15" y=$(pie) font-size="13">N = $(t.N) · K = $(t.K) · α = 0</text>
      <text x="944" y=$(pie) text-anchor="end" font-size="13">$(vista) · $(length(visibles)) $(length(visibles)==1 ? "transición" : "transiciones")</text>
    </svg>
    """)
end
