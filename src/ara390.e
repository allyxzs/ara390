class ARA390
   --
   -- ARA 390 -- Valores extremos em Eiffel.
   -- GEV e GPD, Fisher-Tippett, maximos de blocos, nivel de retorno
   -- e estimador de Hill. Livro de registro de mares do farol:
   -- cada mare alta anotada a tinta azul, a maior prevista.
   --
   -- Compilar: se compile -boost -no_gc -o ara390 ara390.e
   -- (o lancador bin/ara390 faz isso sozinho na primeira chamada)
   --

insert
   ARGUMENTS
      redefine out_in_tagged_out_memory
      end

create {ANY}
   make

feature {ANY} -- Constantes do registro

   mu_padrao: REAL_64 10.0
   sigma_padrao: REAL_64 2.0
   gama_euler: REAL_64 0.5772156649015329
   pi: REAL_64 3.141592653589793

feature {} -- Estado do gerador deterministico (LCG)

   estado: INTEGER_64

   semear (semente: INTEGER_64)
      do
         estado := semente
      end

   uniforme: REAL_64
         -- LCG classico: estado = (1103515245*estado + 12345) mod 2^31.
         -- Devolve u em (0,1), nunca 0 nem 1.
      do
         estado := (1103515245 * estado + 12345) \\ 2147483648
         Result := (estado.to_real_64 + 0.5) / 2147483648.0
      end

feature {ANY} -- Formatacao

   fmt (x: REAL_64; casas: INTEGER): STRING
      do
         Result := x.to_string_format(casas)
      end

   linha (s: STRING)
      do
         io.put_string(s)
         io.put_new_line
      end

feature {ANY} -- GEV (distribuicao generalizada de valores extremos)

   gev_cdf (x, mu, sigma, xi: REAL_64): REAL_64
         -- G(x) = exp(-(1+xi*(x-mu)/sigma)^(-1/xi)); xi=0: Gumbel.
      local
         t: REAL_64
      do
         if xi.abs < 0.000000000001 then
            Result := (- (-(x - mu) / sigma).exp).exp
         else
            t := 1.0 + xi * (x - mu) / sigma
            if t <= 0.0 then
               if xi > 0.0 then
                  Result := 0.0
               else
                  Result := 1.0
               end
            else
               Result := (- (t.pow(-1.0 / xi))).exp
            end
         end
      end

   gev_quantil (p, mu, sigma, xi: REAL_64): REAL_64
      do
         if xi.abs < 0.000000000001 then
            Result := mu - sigma * (-p.log).log
         else
            Result := mu + sigma / xi * ((-p.log).pow(-xi) - 1.0)
         end
      end

   nivel_retorno (t_anos: REAL_64; mu, sigma, xi: REAL_64): REAL_64
         -- Nivel excedido em media uma vez a cada T anos (blocos anuais).
      do
         Result := gev_quantil(1.0 - 1.0 / t_anos, mu, sigma, xi)
      end

   extremo_superior (mu, sigma, xi: REAL_64): REAL_64
         -- Para xi<0 (Weibull) ha teto finito mu - sigma/xi.
      do
         Result := mu - sigma / xi
      end

   tipo_gev (xi: REAL_64): STRING
      do
         if xi > 0.000000000001 then
            Result := "Frechet (cauda pesada, sem teto)"
         elseif xi < -0.000000000001 then
            Result := "Weibull (teto finito)"
         else
            Result := "Gumbel (cauda leve)"
         end
      end

feature {ANY} -- GPD (Pareto generalizada, excedencias POT)

   gpd_sf (y, sigma, xi: REAL_64): REAL_64
         -- P(X > u+y | X > u) = (1+xi*y/sigma)^(-1/xi); xi=0: exp(-y/sigma).
      local
         t: REAL_64
      do
         if y <= 0.0 then
            Result := 1.0
         elseif xi.abs < 0.000000000001 then
            Result := (-y / sigma).exp
         else
            t := 1.0 + xi * y / sigma
            if t <= 0.0 then
               Result := 0.0
            else
               Result := t.pow(-1.0 / xi)
            end
         end
      end

   gpd_excedencia (prob, sigma, xi: REAL_64): REAL_64
         -- y tal que P(X > u+y | X > u) = prob.
      do
         if xi.abs < 0.000000000001 then
            Result := -sigma * prob.log
         else
            Result := sigma / xi * (prob.pow(-xi) - 1.0)
         end
      end

   gpd_media_excesso (sigma, xi: REAL_64): REAL_64
         -- E[X-u | X>u] = sigma/(1-xi), para xi<1.
      do
         Result := sigma / (1.0 - xi)
      end

   pot_retorno (t_anos, u, sigma, xi, lambda: REAL_64): REAL_64
         -- Nivel de retorno POT: lambda excedencias por ano acima de u.
      do
         if xi.abs < 0.000000000001 then
            Result := u + sigma * (t_anos * lambda).log
         else
            Result := u + sigma / xi * ((t_anos * lambda).pow(xi) - 1.0)
         end
      end

feature {ANY} -- Fisher-Tippett: tres dominios de atracao

   ft_exponencial (n: INTEGER; x: REAL_64): REAL_64
         -- P(max de n Exp(1) <= ln n + x), exato.
      do
         Result := (1.0 - (-(n.to_real_64.log + x)).exp).pow(n.to_real_64)
      end

   ft_uniforme (n: INTEGER): REAL_64
         -- P(max de n U[0,1] <= 1 - 1/n) = (1-1/n)^n -> e^-1.
      do
         Result := (1.0 - 1.0 / n.to_real_64).pow(n.to_real_64)
      end

   ft_pareto (n: INTEGER; x: REAL_64): REAL_64
         -- P(max de n Pareto(alpha=2) <= sqrt(n)*x) -> exp(-1/x^2).
      do
         Result := (1.0 - 1.0 / (n.to_real_64 * x * x)).pow(n.to_real_64)
      end

   gumbel_cdf (x: REAL_64): REAL_64
      do
         Result := (- (-x).exp).exp
      end

feature {ANY} -- Maximos de blocos (simulacao deterministica)

   bloco_media: REAL_64
   bloco_dp: REAL_64
   bloco_mu: REAL_64
   bloco_sigma: REAL_64
   bloco_maximo: REAL_64
   bloco_minimo: REAL_64

   simular_blocos
         -- 50 blocos anuais de 365 observacoes Exp(1), semente 390.
         -- Ajuste Gumbel pelo metodo dos momentos:
         -- sigma = dp*sqrt(6)/pi, mu = media - gama*sigma.
      local
         b, i: INTEGER
         m, v, soma, soma2: REAL_64
      do
         semear(390)
         soma := 0.0
         soma2 := 0.0
         bloco_maximo := -1.0
         bloco_minimo := 1000000.0
         from
            b := 1
         until
            b > 50
         loop
            m := 0.0
            from
               i := 1
            until
               i > 365
            loop
               v := -(1.0 - uniforme).log
               if v > m then
                  m := v
               end
               i := i + 1
            end
            soma := soma + m
            soma2 := soma2 + m * m
            if m > bloco_maximo then
               bloco_maximo := m
            end
            if m < bloco_minimo then
               bloco_minimo := m
            end
            b := b + 1
         end
         bloco_media := soma / 50.0
         bloco_dp := (soma2 / 50.0 - bloco_media * bloco_media).sqrt
            * (50.0 / 49.0).sqrt
         bloco_sigma := bloco_dp * 6.0.sqrt / pi
         bloco_mu := bloco_media - gama_euler * bloco_sigma
      end

feature {ANY} -- Estimador de Hill

   hill_xi: REAL_64
   hill_limiar: REAL_64

   simular_hill (k: INTEGER)
         -- Amostra Pareto(alpha=2), n=2000, semente 390.
         -- Hill(k) = (1/k) * soma_{i=1..k} log(X_(i)/X_(k+1)),
         -- X_(i) em ordem decrescente. Verdadeiro xi = 1/alpha = 0.5.
      local
         xs: ARRAY[REAL_64]
         i: INTEGER
         soma: REAL_64
      do
         semear(390)
         create xs.make(1, 2000)
         from
            i := 1
         until
            i > 2000
         loop
            xs.put((1.0 - uniforme).pow(-0.5), i)
            i := i + 1
         end
         ordenar(xs, 1, 2000)
         -- xs crescente: os k maiores sao xs[2000], ..., xs[2001-k];
         -- o limiar X_(k+1) e xs[2000-k].
         hill_limiar := xs.item(2000 - k)
         soma := 0.0
         from
            i := 0
         until
            i >= k
         loop
            soma := soma + (xs.item(2000 - i) / hill_limiar).log
            i := i + 1
         end
         hill_xi := soma / k.to_real_64
      end

   ordenar (a: ARRAY[REAL_64]; lo, hi: INTEGER)
         -- Quicksort crescente, recursivo.
      local
         i, j: INTEGER
         pivo, tmp: REAL_64
      do
         if lo < hi then
            pivo := a.item((lo + hi) // 2)
            i := lo
            j := hi
            from
            until
               i > j
            loop
               from
               until
                  a.item(i) >= pivo
               loop
                  i := i + 1
               end
               from
               until
                  a.item(j) <= pivo
               loop
                  j := j - 1
               end
               if i <= j then
                  tmp := a.item(i)
                  a.put(a.item(j), i)
                  a.put(tmp, j)
                  i := i + 1
                  j := j - 1
               end
            end
            ordenar(a, lo, j)
            ordenar(a, i, hi)
         end
      end

feature {ANY} -- Comandos de texto

   cmd_gev
      local
         xis: ARRAY[REAL_64]
         i: INTEGER
         xi: REAL_64
      do
         create xis.make(1, 3)
         xis.put(-0.2, 1)
         xis.put(0.0, 2)
         xis.put(0.2, 3)
         linha("REGISTRO 1 - A GEV: tres tipos de mare maxima (mu=10, sigma=2)")
         from
            i := 1
         until
            i > 3
         loop
            xi := xis.item(i)
            linha("xi=" + fmt(xi, 1) + "  " + tipo_gev(xi)
               + ": mediana " + fmt(gev_quantil(0.5, mu_padrao, sigma_padrao, xi), 6)
               + ", q90 " + fmt(gev_quantil(0.9, mu_padrao, sigma_padrao, xi), 6)
               + ", q99 " + fmt(gev_quantil(0.99, mu_padrao, sigma_padrao, xi), 6))
            i := i + 1
         end
         linha("Com xi=-0.2 ha teto finito: mu-sigma/xi = "
            + fmt(extremo_superior(mu_padrao, sigma_padrao, -0.2), 6)
            + " (nenhuma mare passa dai).")
         linha("Gumbel (xi=0): media mu+gama*sigma = "
            + fmt(mu_padrao + gama_euler * sigma_padrao, 6)
            + ", variancia pi^2*sigma^2/6 = "
            + fmt(pi * pi * sigma_padrao * sigma_padrao / 6.0, 6) + ".")
      end

   cmd_retorno (t_anos: INTEGER)
      local
         ts: ARRAY[INTEGER]
         i, t: INTEGER
      do
         if t_anos > 0 then
            linha("Nivel de retorno de " + t_anos.out + " anos (mu=10, sigma=2):")
            linha("  xi=-0.2 (Weibull): "
               + fmt(nivel_retorno(t_anos.to_real_64, mu_padrao, sigma_padrao, -0.2), 6))
            linha("  xi= 0.0 (Gumbel):  "
               + fmt(nivel_retorno(t_anos.to_real_64, mu_padrao, sigma_padrao, 0.0), 6))
            linha("  xi= 0.2 (Frechet): "
               + fmt(nivel_retorno(t_anos.to_real_64, mu_padrao, sigma_padrao, 0.2), 6))
         else
            create ts.make(1, 4)
            ts.put(10, 1)
            ts.put(50, 2)
            ts.put(100, 3)
            ts.put(500, 4)
            linha("REGISTRO 2 - Nivel de retorno z_T (mu=10, sigma=2)")
            linha("T(anos)   xi=-0.2    xi=0.0     xi=0.2")
            from
               i := 1
            until
               i > 4
            loop
               t := ts.item(i)
               linha(t.out + "        "
                  + fmt(nivel_retorno(t.to_real_64, mu_padrao, sigma_padrao, -0.2), 6)
                  + "  "
                  + fmt(nivel_retorno(t.to_real_64, mu_padrao, sigma_padrao, 0.0), 6)
                  + "  "
                  + fmt(nivel_retorno(t.to_real_64, mu_padrao, sigma_padrao, 0.2), 6))
               i := i + 1
            end
            linha("A mare de 100 anos: 16.014929 (Weibull), 19.200298 (Gumbel),")
            linha("25.093653 (Frechet). O sinal de xi decide o tamanho do raro.")
         end
      end

   cmd_blocos
      do
         simular_blocos
         linha("REGISTRO 3 - Maximos de blocos: 50 anos x 365 dias Exp(1), semente 390")
         linha("Media dos maximos anuais: " + fmt(bloco_media, 6)
            + "  (teorico ln 365 + gama = " + fmt(365.0.log + gama_euler, 6) + ")")
         linha("Desvio-padrao: " + fmt(bloco_dp, 6)
            + "  (teorico pi/sqrt(6) = " + fmt(pi / 6.0.sqrt, 6) + ")")
         linha("Menor maximo anual: " + fmt(bloco_minimo, 6)
            + "   maior: " + fmt(bloco_maximo, 6))
         linha("Ajuste Gumbel (momentos): mu=" + fmt(bloco_mu, 6)
            + " (teorico ln 365 = " + fmt(365.0.log, 6) + "), sigma="
            + fmt(bloco_sigma, 6) + " (teorico 1)")
         linha("Nivel de retorno de 100 anos pelo ajuste: "
            + fmt(nivel_retorno(100.0, bloco_mu, bloco_sigma, 0.0), 6))
      end

   cmd_fisher
      do
         linha("REGISTRO 4 - Fisher-Tippett: o maximo normalizado converge")
         linha("Exponencial -> Gumbel: P(M_n <= ln n) exato vs exp(-1)=0.367879")
         linha("  n=10: " + fmt(ft_exponencial(10, 0.0), 6)
            + "   n=100: " + fmt(ft_exponencial(100, 0.0), 6)
            + "   n=1000: " + fmt(ft_exponencial(1000, 0.0), 6))
         linha("  P(M_n <= ln n + 1): n=1000 da " + fmt(ft_exponencial(1000, 1.0), 6)
            + " vs Gumbel " + fmt(gumbel_cdf(1.0), 6))
         linha("Uniforme -> Weibull: P(M_n <= 1-1/n) = (1-1/n)^n")
         linha("  n=10: " + fmt(ft_uniforme(10), 6)
            + "   n=100: " + fmt(ft_uniforme(100), 6) + "  (limite e^-1)")
         linha("Pareto(alpha=2) -> Frechet: P(M_n <= 2*sqrt(n)) -> exp(-1/4)=0.778801")
         linha("  n=100: " + fmt(ft_pareto(100, 2.0), 6)
            + "   n=10000: " + fmt(ft_pareto(10000, 2.0), 6))
         linha("Tres mares, tres limites: e toda a GEV que o teorema permite.")
      end

   cmd_gpd
      do
         linha("REGISTRO 5 - Excedencias (POT/GPD): limiar u=5, sigma=1.5, xi=0.25")
         linha("P(X > u+3 | X > u) = " + fmt(gpd_sf(3.0, 1.5, 0.25), 6)
            + "  (xi=0 daria " + fmt(gpd_sf(3.0, 1.5, 0.0), 6)
            + "; xi=-0.1, " + fmt(gpd_sf(3.0, 1.5, -0.1), 6) + ")")
         linha("Excedencia de 1%%: y = " + fmt(gpd_excedencia(0.01, 1.5, 0.25), 6)
            + " acima do limiar (xi=0: " + fmt(gpd_excedencia(0.01, 1.5, 0.0), 6) + ")")
         linha("Excesso medio E[X-u|X>u] = sigma/(1-xi) = "
            + fmt(gpd_media_excesso(1.5, 0.25), 6))
         linha("Com lambda=4 excedencias/ano: retorno de 10 anos = "
            + fmt(pot_retorno(10.0, 5.0, 1.5, 0.25, 4.0), 6)
            + ", de 100 anos = " + fmt(pot_retorno(100.0, 5.0, 1.5, 0.25, 4.0), 6))
         linha("Nao e preciso esperar o fim do ano: toda mare acima do limiar conta.")
      end

   cmd_hill (k: INTEGER)
      local
         ks: ARRAY[INTEGER]
         i, kk: INTEGER
      do
         if k > 0 then
            simular_hill(k)
            linha("Hill(k=" + k.out + ") em Pareto(alpha=2), n=2000, semente 390:")
            linha("  xi estimado = " + fmt(hill_xi, 6)
               + "  (verdadeiro 0.5), alpha = " + fmt(1.0 / hill_xi, 6)
               + ", limiar = " + fmt(hill_limiar, 6))
         else
            create ks.make(1, 4)
            ks.put(50, 1)
            ks.put(100, 2)
            ks.put(200, 3)
            ks.put(400, 4)
            linha("REGISTRO 6 - Estimador de Hill: Pareto(alpha=2), n=2000, semente 390")
            from
               i := 1
            until
               i > 4
            loop
               kk := ks.item(i)
               simular_hill(kk)
               linha("k=" + kk.out + ": xi=" + fmt(hill_xi, 6)
                  + "  alpha=" + fmt(1.0 / hill_xi, 6)
                  + "  limiar=" + fmt(hill_limiar, 6))
               i := i + 1
            end
            linha("O verdadeiro e xi=0.5 (alpha=2): Hill le a cauda pelas maiores mares.")
         end
      end

   cmd_demo
      do
         linha("ARA 390 - Valores extremos em Eiffel")
         linha("A maior mare, prevista")
         linha("Livro de registro do farol: mu=10, sigma=2, semente 390.")
         linha("")
         cmd_gev
         linha("")
         cmd_retorno(0)
         linha("")
         cmd_blocos
         linha("")
         cmd_fisher
         linha("")
         cmd_gpd
         linha("")
         cmd_hill(0)
         linha("")
         linha("Fim do registro. O raro nao e ruido: tem distribuicao propria.")
      end

   cmd_ajuda
      do
         linha("ARA 390 - Valores extremos em Eiffel (GEV/GPD, Fisher-Tippett, Hill)")
         linha("Uso: ara390 <comando> [argumento]")
         linha("  --version     ARA 390 1.0.0")
         linha("  demo          demonstracao deterministica completa")
         linha("  gev           quantis da GEV para xi=-0.2, 0, 0.2 (mu=10, sigma=2)")
         linha("  retorno [T]   nivel de retorno de T anos (sem T: tabela)")
         linha("  blocos        maximos de blocos simulados + ajuste Gumbel")
         linha("  fisher        Fisher-Tippett: tres dominios de atracao")
         linha("  gpd           excedencias POT / Pareto generalizada")
         linha("  hill [k]      estimador de Hill em Pareto(alpha=2) simulado")
         linha("  grafico       SVG dos niveis de retorno (stdout)")
         linha("  pagina        pagina HTML do livro de registro (stdout)")
         linha("  api <rota> [n]  JSON: resumo, gev, retorno, blocos, fisher, gpd, hill")
         linha("  testes        verificacoes internas em Eiffel")
         linha("  ajuda         esta ajuda")
         linha("Web: make serve sobe 127.0.0.1:3900 (despachante Python).")
      end

feature {ANY} -- Grafico SVG (gerado pelo nucleo)

   cmd_grafico
         -- Curvas de nivel de retorno z_T x T (escala log) para tres xi.
      local
         s: STRING
         xis: ARRAY[REAL_64]
         cores: ARRAY[STRING]
         i, j: INTEGER
         t, z, px, py: REAL_64
      do
         create xis.make(1, 3)
         xis.put(-0.2, 1)
         xis.put(0.0, 2)
         xis.put(0.2, 3)
         create cores.make(1, 3)
         cores.put("#7a8a99", 1)
         cores.put("#1d4e89", 2)
         cores.put("#b03a2e", 3)
         s := "<?xml version=%"1.0%" encoding=%"UTF-8%"?>"
         s.append("<svg xmlns=%"http://www.w3.org/2000/svg%" width=%"820%" height=%"460%" viewBox=%"0 0 820 460%">")
         s.append("<rect width=%"820%" height=%"460%" fill=%"#f4f6f8%"/>")
         s.append("<rect x=%"18%" y=%"18%" width=%"784%" height=%"424%" fill=%"none%" stroke=%"#1d4e89%" stroke-width=%"2%"/>")
         s.append("<text x=%"410%" y=%"56%" text-anchor=%"middle%" font-family=%"Georgia,serif%" font-size=%"25%" fill=%"#16324f%">Nivel de retorno da mare maxima</text>")
         s.append("<text x=%"410%" y=%"82%" text-anchor=%"middle%" font-family=%"Georgia,serif%" font-size=%"15%" fill=%"#4a5a68%">GEV mu=10, sigma=2 - z_T contra T (anos, escala log)</text>")
         -- regua do marégrafo: linhas horizontais a cada 5 unidades
         from
            j := 0
         until
            j > 6
         loop
            py := 390.0 - j.to_real_64 * 45.0
            s.append("<line x1=%"80%" y1=%"" + fmt(py, 1) + "%" x2=%"760%" y2=%"" + fmt(py, 1)
               + "%" stroke=%"#c9d4de%" stroke-width=%"1%"/>")
            s.append("<text x=%"70%" y=%"" + fmt(py + 4.0, 1)
               + "%" text-anchor=%"end%" font-size=%"13%" fill=%"#4a5a68%">"
               + (j * 5 + 10).out + "</text>")
            j := j + 1
         end
         s.append("<line x1=%"80%" y1=%"390%" x2=%"760%" y2=%"390%" stroke=%"#16324f%" stroke-width=%"2%"/>")
         s.append("<line x1=%"80%" y1=%"100%" x2=%"80%" y2=%"390%" stroke=%"#16324f%" stroke-width=%"1%"/>")
         from
            i := 1
         until
            i > 3
         loop
            s.append("<polyline fill=%"none%" stroke=%"" + cores.item(i)
               + "%" stroke-width=%"3%" points=%"")
            from
               j := 0
            until
               j > 40
            loop
               t := (j.to_real_64 / 40.0 * 3.0 * 10.0.log).exp
               z := nivel_retorno(t, mu_padrao, sigma_padrao, xis.item(i))
               px := 80.0 + j.to_real_64 / 40.0 * 680.0
               py := 390.0 - (z - 10.0) / 5.0 * 45.0
               if py < 100.0 then
                  py := 100.0
               end
               s.append(fmt(px, 1) + "," + fmt(py, 1) + " ")
               j := j + 1
            end
            s.append("%"/>")
            i := i + 1
         end
         s.append("<text x=%"90%" y=%"416%" font-size=%"13%" fill=%"#4a5a68%">1 ano</text>")
         s.append("<text x=%"700%" y=%"416%" font-size=%"13%" fill=%"#4a5a68%">1000 anos</text>")
         s.append("<text x=%"560%" y=%"150%" font-family=%"Georgia,serif%" font-size=%"16%" fill=%"#b03a2e%">xi=0.2 Frechet</text>")
         s.append("<text x=%"560%" y=%"215%" font-family=%"Georgia,serif%" font-size=%"16%" fill=%"#1d4e89%">xi=0 Gumbel</text>")
         s.append("<text x=%"560%" y=%"262%" font-family=%"Georgia,serif%" font-size=%"16%" fill=%"#7a8a99%">xi=-0.2 Weibull (teto 20)</text>")
         s.append("<text x=%"410%" y=%"440%" text-anchor=%"middle%" font-family=%"Georgia,serif%" font-style=%"italic%" font-size=%"15%" fill=%"#4a5a68%">ARA 390 - A maior mare, prevista</text>")
         s.append("</svg>")
         linha(s)
      end

feature {ANY} -- Pagina HTML (livro de registro de mares)

   cmd_pagina
      local
         s: STRING
      do
         simular_blocos
         simular_hill(200)
         s := "<!DOCTYPE html>%N<html lang=%"pt-BR%">%N<head>%N<meta charset=%"utf-8%">%N"
         s.append("<title>ARA 390 - Valores extremos</title>%N<style>%N")
         s.append("body{background:#eef2f5;color:#16324f;font-family:Georgia,serif;margin:0;padding:32px 16px}%N")
         s.append(".livro{max-width:760px;margin:0 auto;background:#fbfcfd;border:2px solid #1d4e89;padding:36px 44px}%N")
         s.append("h1{font-size:40px;margin:0;text-align:center;letter-spacing:2px}%N")
         s.append(".sub{text-align:center;color:#4a5a68;margin:6px 0 2px}%N")
         s.append(".slogan{text-align:center;font-style:italic;color:#1d4e89;margin:0 0 18px}%N")
         s.append("h2{font-size:19px;border-bottom:1px solid #c9d4de;padding-bottom:4px;margin-top:26px}%N")
         s.append("table{border-collapse:collapse;width:100%%;font-size:16px}%N")
         s.append("td,th{border-bottom:1px dotted #9fb4c6;padding:6px 8px;text-align:right}%N")
         s.append("td:first-child,th:first-child{text-align:left}%N")
         s.append(".nota{color:#4a5a68;font-size:15px;line-height:1.55}%N")
         s.append(".rodape{text-align:center;color:#4a5a68;font-size:14px;margin-top:28px}%N")
         s.append("</style>%N</head>%N<body>%N<div class=%"livro%">%N")
         s.append("<p class=%"sub%">FAROL - LIVRO DE REGISTRO DE MARES</p>%N")
         s.append("<h1>ARA 390</h1>%N<p class=%"sub%">Valores extremos em Eiffel</p>%N")
         s.append("<p class=%"slogan%">A maior mare, prevista</p>%N")
         s.append("<h2>Nivel de retorno (GEV mu=10, sigma=2)</h2>%N<table>%N")
         s.append("<tr><th>T (anos)</th><th>xi=-0.2 Weibull</th><th>xi=0 Gumbel</th><th>xi=0.2 Frechet</th></tr>%N")
         s.append(linha_tabela(10))
         s.append(linha_tabela(50))
         s.append(linha_tabela(100))
         s.append(linha_tabela(500))
         s.append("</table>%N")
         s.append("<p class=%"nota%">A mare de 100 anos vai de 16.014929 (Weibull, com teto "
            + "finito em 20) a 25.093653 (Frechet, cauda pesada). O sinal de xi, "
            + "estimado dos registros, decide o tamanho do raro.</p>%N")
         s.append("<h2>Maximos de blocos (50 anos x 365 dias, semente 390)</h2>%N")
         s.append("<p class=%"nota%">Media dos maximos anuais " + fmt(bloco_media, 6)
            + ", ajuste Gumbel mu=" + fmt(bloco_mu, 6) + ", sigma=" + fmt(bloco_sigma, 6)
            + " (teorico mu=ln 365=5.899897, sigma=1).</p>%N")
         s.append("<h2>Excedencias e Hill</h2>%N")
         s.append("<p class=%"nota%">GPD com limiar u=5, sigma=1.5, xi=0.25: "
            + "P(X&gt;u+3|X&gt;u)=" + fmt(gpd_sf(3.0, 1.5, 0.25), 6)
            + ", retorno POT de 100 anos " + fmt(pot_retorno(100.0, 5.0, 1.5, 0.25, 4.0), 6)
            + ". Hill(k=200) em Pareto(alpha=2): xi=" + fmt(hill_xi, 6)
            + " (verdadeiro 0.5).</p>%N")
         s.append("<p class=%"rodape%">ARA 390 - nucleo em Eiffel, despachante em 127.0.0.1:3900 - "
            + "API em /api/resumo, /api/retorno?n=100, /api/hill?n=200</p>%N")
         s.append("</div>%N</body>%N</html>")
         linha(s)
      end

   linha_tabela (t: INTEGER): STRING
      do
         Result := "<tr><td>" + t.out + "</td><td>"
            + fmt(nivel_retorno(t.to_real_64, mu_padrao, sigma_padrao, -0.2), 6)
            + "</td><td>"
            + fmt(nivel_retorno(t.to_real_64, mu_padrao, sigma_padrao, 0.0), 6)
            + "</td><td>"
            + fmt(nivel_retorno(t.to_real_64, mu_padrao, sigma_padrao, 0.2), 6)
            + "</td></tr>%N"
      end

feature {ANY} -- API JSON

   cmd_api (rota: STRING; n: INTEGER)
      do
         if rota.is_equal("resumo") then
            simular_hill(200)
            linha("{%"projeto%":%"ARA 390%",%"tema%":%"valores extremos%","
               + "%"linguagem%":%"Eiffel%",%"slogan%":%"A maior mare, prevista%","
               + "%"retorno_100_xi_0%":" + fmt(nivel_retorno(100.0, mu_padrao, sigma_padrao, 0.0), 6)
               + ",%"retorno_100_xi_0_2%":" + fmt(nivel_retorno(100.0, mu_padrao, sigma_padrao, 0.2), 6)
               + ",%"hill_k200%":" + fmt(hill_xi, 6) + "}")
         elseif rota.is_equal("gev") then
            linha("{%"mu%":10,%"sigma%":2,"
               + "%"q99_xi_menos_0_2%":" + fmt(gev_quantil(0.99, mu_padrao, sigma_padrao, -0.2), 6)
               + ",%"q99_xi_0%":" + fmt(gev_quantil(0.99, mu_padrao, sigma_padrao, 0.0), 6)
               + ",%"q99_xi_0_2%":" + fmt(gev_quantil(0.99, mu_padrao, sigma_padrao, 0.2), 6)
               + ",%"teto_xi_menos_0_2%":" + fmt(extremo_superior(mu_padrao, sigma_padrao, -0.2), 6) + "}")
         elseif rota.is_equal("retorno") then
            linha("{%"t_anos%":" + n.out
               + ",%"xi_menos_0_2%":" + fmt(nivel_retorno(n.to_real_64, mu_padrao, sigma_padrao, -0.2), 6)
               + ",%"xi_0%":" + fmt(nivel_retorno(n.to_real_64, mu_padrao, sigma_padrao, 0.0), 6)
               + ",%"xi_0_2%":" + fmt(nivel_retorno(n.to_real_64, mu_padrao, sigma_padrao, 0.2), 6) + "}")
         elseif rota.is_equal("blocos") then
            simular_blocos
            linha("{%"blocos%":50,%"dias%":365,%"media%":" + fmt(bloco_media, 6)
               + ",%"dp%":" + fmt(bloco_dp, 6)
               + ",%"mu_ajustado%":" + fmt(bloco_mu, 6)
               + ",%"sigma_ajustado%":" + fmt(bloco_sigma, 6)
               + ",%"maior_maximo%":" + fmt(bloco_maximo, 6) + "}")
         elseif rota.is_equal("fisher") then
            linha("{%"exp_n1000%":" + fmt(ft_exponencial(1000, 0.0), 6)
               + ",%"gumbel_0%":" + fmt(gumbel_cdf(0.0), 6)
               + ",%"uniforme_n100%":" + fmt(ft_uniforme(100), 6)
               + ",%"pareto_n10000%":" + fmt(ft_pareto(10000, 2.0), 6)
               + ",%"frechet_limite%":" + fmt((-0.25).exp, 6) + "}")
         elseif rota.is_equal("gpd") then
            linha("{%"u%":5,%"sigma%":1.5,%"xi%":0.25,"
               + "%"p_exceder_3%":" + fmt(gpd_sf(3.0, 1.5, 0.25), 6)
               + ",%"excedencia_1pct%":" + fmt(gpd_excedencia(0.01, 1.5, 0.25), 6)
               + ",%"excesso_medio%":" + fmt(gpd_media_excesso(1.5, 0.25), 6)
               + ",%"retorno_pot_100%":" + fmt(pot_retorno(100.0, 5.0, 1.5, 0.25, 4.0), 6) + "}")
         elseif rota.is_equal("hill") then
            simular_hill(n)
            linha("{%"k%":" + n.out + ",%"n%":2000,%"xi%":" + fmt(hill_xi, 6)
               + ",%"alpha%":" + fmt(1.0 / hill_xi, 6)
               + ",%"limiar%":" + fmt(hill_limiar, 6) + "}")
         else
            linha("{%"erro%":%"rota desconhecida%"}")
         end
      end

feature {ANY} -- Testes internos

   total: INTEGER
   falhas: INTEGER

   conferir (condicao: BOOLEAN; nome: STRING)
      do
         total := total + 1
         if not condicao then
            falhas := falhas + 1
            linha("FALHOU: " + nome)
         end
      end

   perto (a, b, tol: REAL_64): BOOLEAN
      do
         Result := (a - b).abs <= tol
      end

   cmd_testes
      local
         i: INTEGER
         u: REAL_64
         ok: BOOLEAN
      do
         total := 0
         falhas := 0
         -- GEV quantis (ancoras calculadas independentemente em Python)
         conferir(perto(gev_quantil(0.5, 10.0, 2.0, 0.0), 10.733026, 0.000001), "GEV xi=0 mediana")
         conferir(perto(gev_quantil(0.9, 10.0, 2.0, 0.0), 14.500735, 0.000001), "GEV xi=0 q90")
         conferir(perto(gev_quantil(0.99, 10.0, 2.0, 0.0), 19.200298, 0.000001), "GEV xi=0 q99")
         conferir(perto(gev_quantil(0.5, 10.0, 2.0, 0.2), 10.760561, 0.000001), "GEV xi=0.2 mediana")
         conferir(perto(gev_quantil(0.9, 10.0, 2.0, 0.2), 15.684274, 0.000001), "GEV xi=0.2 q90")
         conferir(perto(gev_quantil(0.99, 10.0, 2.0, 0.2), 25.093653, 0.000001), "GEV xi=0.2 q99")
         conferir(perto(gev_quantil(0.5, 10.0, 2.0, -0.2), 10.706804, 0.000001), "GEV xi=-0.2 mediana")
         conferir(perto(gev_quantil(0.9, 10.0, 2.0, -0.2), 13.624187, 0.000001), "GEV xi=-0.2 q90")
         conferir(perto(gev_quantil(0.99, 10.0, 2.0, -0.2), 16.014929, 0.000001), "GEV xi=-0.2 q99")
         -- CDF inverte o quantil
         conferir(perto(gev_cdf(gev_quantil(0.9, 10.0, 2.0, 0.2), 10.0, 2.0, 0.2), 0.9, 0.000000001), "GEV cdf(quantil) xi=0.2")
         conferir(perto(gev_cdf(gev_quantil(0.99, 10.0, 2.0, 0.0), 10.0, 2.0, 0.0), 0.99, 0.000000001), "GEV cdf(quantil) xi=0")
         conferir(perto(gev_cdf(gev_quantil(0.5, 10.0, 2.0, -0.2), 10.0, 2.0, -0.2), 0.5, 0.000000001), "GEV cdf(quantil) xi=-0.2")
         conferir(perto(gev_cdf(10.0, 10.0, 2.0, 0.0), 0.367879, 0.000001), "Gumbel cdf(mu)=e^-1")
         -- teto e suporte
         conferir(perto(extremo_superior(10.0, 2.0, -0.2), 20.0, 0.000000001), "teto xi=-0.2 e 20")
         conferir(gev_cdf(21.0, 10.0, 2.0, -0.2) = 1.0, "acima do teto cdf=1")
         conferir(gev_cdf(0.0, 10.0, 2.0, 0.2) = 0.0, "abaixo do suporte Frechet cdf=0")
         conferir(gev_quantil(0.99, 10.0, 2.0, -0.2) < 20.0, "q99 Weibull abaixo do teto")
         -- nivel de retorno
         conferir(perto(nivel_retorno(100.0, 10.0, 2.0, 0.0), 19.200298, 0.000001), "retorno 100 xi=0")
         conferir(perto(nivel_retorno(100.0, 10.0, 2.0, 0.2), 25.093653, 0.000001), "retorno 100 xi=0.2")
         conferir(perto(nivel_retorno(100.0, 10.0, 2.0, -0.2), 16.014929, 0.000001), "retorno 100 xi=-0.2")
         conferir(perto(nivel_retorno(10.0, 10.0, 2.0, 0.2), 15.684274, 0.000001), "retorno 10 xi=0.2")
         conferir(perto(nivel_retorno(50.0, 10.0, 2.0, 0.0), 17.803877, 0.000001), "retorno 50 xi=0")
         conferir(perto(nivel_retorno(500.0, 10.0, 2.0, 0.2), 34.650306, 0.000001), "retorno 500 xi=0.2")
         conferir(perto(nivel_retorno(500.0, 10.0, 2.0, -0.2), 17.114023, 0.000001), "retorno 500 xi=-0.2")
         conferir(nivel_retorno(500.0, 10.0, 2.0, 0.2) > nivel_retorno(100.0, 10.0, 2.0, 0.2), "retorno cresce com T")
         conferir(nivel_retorno(100.0, 10.0, 2.0, 0.2) > nivel_retorno(100.0, 10.0, 2.0, 0.0), "Frechet acima de Gumbel")
         conferir(nivel_retorno(100.0, 10.0, 2.0, 0.0) > nivel_retorno(100.0, 10.0, 2.0, -0.2), "Gumbel acima de Weibull")
         -- momentos Gumbel
         conferir(perto(mu_padrao + gama_euler * sigma_padrao, 11.154431, 0.000001), "media Gumbel")
         conferir(perto(pi * pi * 4.0 / 6.0, 6.579736, 0.000001), "variancia Gumbel")
         -- Fisher-Tippett
         conferir(perto(ft_exponencial(10, 0.0), 0.348678, 0.000001), "FT exp n=10")
         conferir(perto(ft_exponencial(100, 0.0), 0.366032, 0.000001), "FT exp n=100")
         conferir(perto(ft_exponencial(1000, 0.0), 0.367695, 0.000001), "FT exp n=1000")
         conferir(perto(ft_exponencial(1000, 1.0), 0.692154, 0.000001), "FT exp n=1000 x=1")
         conferir(perto(gumbel_cdf(0.0), 0.367879, 0.000001), "Gumbel padrao em 0")
         conferir(perto(gumbel_cdf(1.0), 0.692201, 0.000001), "Gumbel padrao em 1")
         conferir((ft_exponencial(1000, 0.0) - gumbel_cdf(0.0)).abs
            < (ft_exponencial(10, 0.0) - gumbel_cdf(0.0)).abs, "FT exp converge")
         conferir(perto(ft_uniforme(10), 0.348678, 0.000001), "FT uniforme n=10")
         conferir(perto(ft_uniforme(100), 0.366032, 0.000001), "FT uniforme n=100")
         conferir(perto(ft_pareto(100, 2.0), 0.778557, 0.000001), "FT pareto n=100")
         conferir(perto(ft_pareto(10000, 2.0), 0.778798, 0.000001), "FT pareto n=10000")
         conferir(perto((-0.25).exp, 0.778801, 0.000001), "limite Frechet exp(-1/4)")
         -- GPD
         conferir(perto(gpd_sf(3.0, 1.5, 0.0), 0.135335, 0.000001), "GPD sf xi=0")
         conferir(perto(gpd_sf(3.0, 1.5, 0.25), 0.197531, 0.000001), "GPD sf xi=0.25")
         conferir(perto(gpd_sf(3.0, 1.5, -0.1), 0.107374, 0.000001), "GPD sf xi=-0.1")
         conferir(perto(gpd_excedencia(0.01, 1.5, 0.0), 6.907755, 0.000001), "GPD excedencia 1%% xi=0")
         conferir(perto(gpd_excedencia(0.01, 1.5, 0.25), 12.973666, 0.000001), "GPD excedencia 1%% xi=0.25")
         conferir(perto(gpd_excedencia(0.01, 1.5, -0.1), 5.535640, 0.000001), "GPD excedencia 1%% xi=-0.1")
         conferir(perto(gpd_sf(gpd_excedencia(0.01, 1.5, 0.25), 1.5, 0.25), 0.01, 0.000000001), "GPD sf inverte excedencia")
         conferir(perto(gpd_media_excesso(1.5, 0.25), 2.0, 0.000000001), "GPD excesso medio xi=0.25")
         conferir(perto(gpd_media_excesso(1.5, 0.0), 1.5, 0.000000001), "GPD excesso medio xi=0")
         conferir(perto(pot_retorno(10.0, 5.0, 1.5, 0.25, 4.0), 14.089201, 0.000001), "POT retorno 10")
         conferir(perto(pot_retorno(100.0, 5.0, 1.5, 0.25, 4.0), 25.832816, 0.000001), "POT retorno 100")
         conferir(gpd_sf(0.0, 1.5, 0.25) = 1.0, "GPD sf(0)=1")
         conferir(gpd_sf(20.0, 1.5, -0.1) = 0.0, "GPD xi<0 tem teto de excedencia")
         -- LCG deterministico
         semear(390)
         u := uniforme
         conferir(u > 0.0 and u < 1.0, "uniforme em (0,1)")
         ok := True
         from
            i := 1
         until
            i > 1000
         loop
            u := uniforme
            if u <= 0.0 or u >= 1.0 then
               ok := False
            end
            i := i + 1
         end
         conferir(ok, "1000 uniformes em (0,1)")
         -- blocos (ancoras da simulacao com semente 390)
         simular_blocos
         conferir(perto(bloco_media, 6.530606, 0.00001), "blocos media")
         conferir(perto(bloco_dp, 1.233860, 0.00001), "blocos dp")
         conferir(perto(bloco_mu, 5.975304, 0.00001), "blocos mu ajustado")
         conferir(perto(bloco_sigma, 0.962036, 0.00001), "blocos sigma ajustado")
         conferir(bloco_maximo > bloco_media and bloco_minimo < bloco_media, "blocos extremos em volta da media")
         conferir(perto(365.0.log, 5.899897, 0.000001), "ln 365")
         -- Hill (ancoras Pareto alpha=2, n=2000, semente 390)
         simular_hill(50)
         conferir(perto(hill_xi, 0.574776, 0.00001), "Hill k=50")
         simular_hill(100)
         conferir(perto(hill_xi, 0.547718, 0.00001), "Hill k=100")
         simular_hill(200)
         conferir(perto(hill_xi, 0.512021, 0.00001), "Hill k=200")
         conferir(perto(hill_limiar, 3.250377, 0.00001), "Hill limiar k=200")
         conferir(perto(1.0 / hill_xi, 1.953046, 0.00001), "Hill alpha k=200")
         simular_hill(400)
         conferir(perto(hill_xi, 0.531349, 0.00001), "Hill k=400")
         conferir(hill_xi > 0.4 and hill_xi < 0.65, "Hill perto do verdadeiro 0.5")
         -- formatacao
         conferir(fmt(19.200298, 6).is_equal("19.200298"), "fmt 6 casas")
         conferir(fmt(-0.2, 1).is_equal("-0.2"), "fmt negativo")
         conferir(fmt(2.0, 6).is_equal("2.000000"), "fmt inteiro")
         linha("Testes Eiffel: " + (total - falhas).out + "/" + total.out + " passaram")
         if falhas > 0 then
            linha("FALHAS: " + falhas.out)
         end
      end

feature {ANY} -- Entrada

   out_in_tagged_out_memory
      do
      end

   make
      local
         cmd: STRING
         n: INTEGER
      do
         if argument_count = 0 then
            cmd_ajuda
         else
            cmd := argument(1)
            n := 0
            if argument_count >= 2 and then argument(2).is_integer then
               n := argument(2).to_integer
            end
            if cmd.is_equal("--version") or cmd.is_equal("versao") then
               linha("ARA 390 1.0.0")
            elseif cmd.is_equal("demo") then
               cmd_demo
            elseif cmd.is_equal("gev") then
               cmd_gev
            elseif cmd.is_equal("retorno") then
               cmd_retorno(n)
            elseif cmd.is_equal("blocos") then
               cmd_blocos
            elseif cmd.is_equal("fisher") then
               cmd_fisher
            elseif cmd.is_equal("gpd") then
               cmd_gpd
            elseif cmd.is_equal("hill") then
               if n >= 10 and n <= 1000 then
                  cmd_hill(n)
               elseif n = 0 then
                  cmd_hill(0)
               else
                  linha("k deve estar entre 10 e 1000")
               end
            elseif cmd.is_equal("grafico") then
               cmd_grafico
            elseif cmd.is_equal("pagina") then
               cmd_pagina
            elseif cmd.is_equal("api") then
               if argument_count >= 2 then
                  n := 100
                  if argument_count >= 3 and then argument(3).is_integer then
                     n := argument(3).to_integer
                  end
                  if argument(2).is_equal("hill") and (n < 10 or n > 1000) then
                     n := 200
                  end
                  if argument(2).is_equal("retorno") and (n < 2 or n > 10000) then
                     n := 100
                  end
                  cmd_api(argument(2), n)
               else
                  linha("{%"erro%":%"rota desconhecida%"}")
               end
            elseif cmd.is_equal("testes") then
               cmd_testes
            elseif cmd.is_equal("ajuda") or cmd.is_equal("--help") then
               cmd_ajuda
            else
               linha("Comando desconhecido: " + cmd)
               cmd_ajuda
            end
         end
      end

end -- class ARA390
