"""
i18n.py - the interface in Portuguese (View > Language): a dictionary of the texts the windows show (labels, buttons,
menus, lists, tooltips), put over every window as it opens. The English text stays the source: each widget keeps
it, so switching back works, and texts the program sets later (results, status messages) stay in English, as do the
plots (for papers) and the Help text.
"""
from PyQt6 import QtCore, QtWidgets

import theme

LANGUAGES = (('en', 'English'), ('pt', 'Português'))
_KEY = '_i18n'

PT = {
    'y axis of graph': 'Eixo y do gráfico', 'y title': 'Título de y',
    'Title': 'Título', 'Edit legend…': 'Editar legenda…',
    'Corrections': 'Correções', 'IR y': 'y do IV', 'As measured': 'Como medido', 'Absorbance': 'Absorbância',
    'ATR correction': 'Correção de ATR', 'Remove spikes (cosmic rays)': 'Remover picos espúrios (raios cósmicos)',
    'Background': 'Fundo', 'Width': 'Largura', 'Rubber band': 'Elástico', 'Asymmetric least squares': 'Mínimos quadrados assimétricos',
    'Strip Cu Kα₂': 'Remover Kα₂ do Cu', 'Wavenumber': 'Número de onda',
    'Infrared': 'Infravermelho', 'Series:': 'Série:', 'all': 'todas', 'Peak table': 'Tabela de picos', 'Data and fit results': 'Dados e resultados dos ajustes', 'Settings': 'Configurações', 'Axis on top': 'Eixo em cima', 'CD units': 'Unidades do DC', 'CD: c, l': 'DC: c, l', 'residues': 'resíduos', 'Average replicates (same x)': 'Média das réplicas (mesmo x)', 'size': 'tamanho', 'Values from': 'Valores de', 'Show:': 'Mostrar:', 'Fluorescence': 'Fluorescência', 'X-ray': 'Raios X',
    'IR': 'IV', 'CD': 'DC',
    'CD: HT limit': 'CD: limite de HT', 'HT voltage': 'Tensão HT',
    'Points and fit tools': 'Pontos e ferramentas de ajuste', 'Click a point to exclude it from the fits': 'Clicar num ponto para excluí-lo dos ajustes',
    'Include all the points': 'Incluir todos os pontos', 'Global fit of the whole spectra…': 'Ajuste global dos espectros inteiros…',
    'Global kinetics…': 'Cinética global…', '&Global kinetics of the map (whole spectrum)…': 'Cinética &global do mapa (espectro inteiro)…',
    '&Inner-filter correction (fluorescence)…': 'Correção de filtro &interno (fluorescência)…', 'Hide the cell blanks': 'Ocultar os brancos das células',
    'fixed': 'fixo', 'Anchors': 'Âncoras', 'Through them': 'Por elas', 'Anchor points': 'Pontos âncora',
    'Straight lines': 'Linhas retas', 'Smooth curve': 'Curva suave',
    'Click the plot to add or remove anchors': 'Clicar no gráfico para pôr ou tirar âncoras',
    'Keep it where I dragged it': 'Manter onde arrastei',
    '&Edit': '&Editar', '&Graph': '&Gráfico', '&Undo': '&Desfazer', '&Redo': '&Refazer',
    '&Simple math on spectra…': '&Matemática com espectros…', '&Dilution correction…': 'Correção de &diluição…',
    'Clear the &blanks of the ticked spectra': 'Limpar os &brancos dos espectros marcados',
    '&Plot details of the selected spectra…': '&Detalhes do gráfico dos espectros selecionados…',
    '&Axes and titles…': '&Eixos e títulos…', '&Legend…': '&Legenda…', 'Add a &vertical line…': 'Adicionar linha &vertical…',
    'Add a &horizontal line…': 'Adicionar linha &horizontal…', 'Add &text…': 'Adicionar &texto…',
    'Add an a&rrow': 'Adicionar &seta', 'Insert a p&icture…': 'Inserir &imagem…',
    'Remove all the annotations of this plot': 'Remover todas as anotações deste gráfico',
    '&Copy the graph': '&Copiar o gráfico', '&Worksheet of this tab…': '&Planilha desta aba…',
    'Export for &Origin (.dat)…': 'Exportar para o &Origin (.dat)…', 'Save this look as a &style…': 'Salvar esta aparência como &estilo…',
    'Rate against c&oncentration…': 'Velocidade contra c&oncentração…', 'Compare the fit &models…': 'Comparar os &modelos de ajuste…',
    '&Integrate the ticked spectra…': '&Integrar os espectros marcados…', 'Batc&h: a whole folder…': 'Em &lote: uma pasta inteira…',
    'Compare models…': 'Comparar modelos…', 'k vs concentration…': 'k contra concentração…', 'Custom equation': 'Equação própria',
    '2nd derivative panel beside': 'Painel da 2ª derivada ao lado', '95 % confidence band of the fit': 'Banda de confiança de 95 % do ajuste',
    'Style': 'Estilo', 'Save…': 'Salvar…', 'Delete': 'Excluir', 'Plot details…': 'Detalhes do gráfico…',
    'Use as the blank of the ticked spectra': 'Usar como branco dos espectros marcados',
    'number of pKa': 'número de pKa', 'all the pKa': 'todos os pKa',
    'Analysis': 'Análise', '&Analysis': '&Análise', 'Wavelengths': 'Comprimentos de onda', 'x axis': 'Eixo x',
    'y axis': 'Eixo y', 'Plot': 'Gráfico', 'Add': 'Adicionar', 'Remove': 'Remover', 'Add the λ cursor': 'Adicionar o cursor λ',
    'Add the λmax of the ticked spectra': 'Adicionar o λmax dos espectros marcados', 'Average over': 'Média em',
    'Only from': 'Só de', 'Time in': 'Tempo em', 'As concentration (µM)': 'Como concentração (µM)',
    'Path length': 'Caminho óptico', 'Lines between the points': 'Linhas entre os pontos', 'Use in analysis': 'Usar na análise',
    'Export the &analysis table…': 'Exportar a tabela de &análise…',
    'Font, sizes, frame, ticks: Spectra tab > Text & axes (both plots).':
        'Fonte, tamanhos, moldura, marcas: aba Espectros > Texto e eixos (os dois gráficos).',
    'Text && axes': 'Texto e eixos', 'Text & axes': 'Texto e eixos', 'Font': 'Fonte', 'Numbers': 'Números',
    'Axis titles': 'Títulos dos eixos', 'Legend': 'Legenda', 'Frame': 'Moldura', 'Ticks': 'Marcas',
    'Minor ticks': 'Marcas menores', 'Grid': 'Grade', 'Decimal comma (0,5)': 'Vírgula decimal (0,5)',
    'Automatic (open in paper style)': 'Automático (aberta no estilo artigo)', 'Full box': 'Caixa completa',
    'Open (left and bottom)': 'Aberta (esquerda e embaixo)', 'Out': 'Para fora', 'In': 'Para dentro',
    'Across': 'Cruzando', 'Automatic (none in paper style)': 'Automático (sem grade no estilo artigo)',
    'On': 'Ligada', 'Off': 'Desligada',
    'Lines && colours': 'Linhas e cores', 'Baseline && subtract': 'Linha de base e subtração',
    'Smoothing && derivative': 'Suavização e derivada',
    'Lines & colours': 'Linhas e cores', 'Peaks': 'Picos', 'Baseline & subtract': 'Linha de base e subtração',
    'Normalise': 'Normalizar', 'Smoothing & derivative': 'Suavização e derivada', 'Plot shape': 'Formato do gráfico',
    'Colours': 'Cores', 'Reverse': 'Inverter', 'Line width': 'Espessura da linha',
    'Colour of the selected spectrum…': 'Cor do espectro selecionado…', 'Colour…': 'Cor…', 'Each its own': 'Cada um a sua',
    'Gradient · blue → red': 'Gradiente · azul → vermelho', 'Gradient · rainbow': 'Gradiente · arco-íris',
    'Shades of blue': 'Tons de azul', 'Shades of red': 'Tons de vermelho', 'Shades of purple': 'Tons de roxo',
    'Shades of grey': 'Tons de cinza', 'Distinct colours': 'Cores distintas', 'Stack spacing': 'Espaçamento',
    'Search in': 'Buscar em', 'Window': 'Janela', 'Order': 'Ordem', 'By': 'Por',
    'Like Origin (height 0.81 × width)': 'Como o Origin (altura 0,81 × largura)',
    'Automatic (Origin 0.81; paper style 0.84)': 'Automático (Origin 0,81; estilo artigo 0,84)',
    'Plot &proportions': '&Proporções do gráfico', 'Automatic (fill; paper style 0.84)': 'Automático (preencher; estilo artigo 0,84)',
    'Fill the plot area': 'Preencher a área do gráfico', 'Like the paper (height 0.84 × width)': 'Como o artigo (altura 0,84 × largura)',
    'Square': 'Quadrado',
    '&Paper-style plots': 'Gráficos estilo &artigo', 'Paper style': 'Estilo de artigo', 'time in': 'tempo em',
    'Custom': 'Personalizado',
    'Plots like a journal figure: open axes, ticks out, no grid; a time series grey (light to black) with the first '
    'spectrum orange and arrows at the bands that rise and fall; kinetics as markers with red fits':
        'Gráficos como figura de revista: eixos abertos, marcas para fora, sem grade; uma série temporal em cinza '
        '(claro a preto) com o primeiro espectro laranja e setas nas bandas que sobem e descem; cinética como '
        'marcadores com ajustes vermelhos',
    'ε of a compound (at its absorption maximum, 1 cm): sets the ε field':
        'ε de um composto (no máximo de absorção, 1 cm): preenche o campo ε',
    # menus
    '&File': '&Arquivo', '&Navigate': '&Navegar', '&View': '&Exibir', '&Analysis': 'A&nálise', '&Help': 'A&juda',
    '&Theme': '&Tema', '&Light': '&Claro', '&Dark': '&Escuro', '&Follow system': '&Seguir o sistema',
    '&Open files…': '&Abrir arquivos…', 'Open &folder…': 'Abrir &pasta…', 'Open &recent': 'Abrir &recentes',
    'Open a &session…': 'Abrir uma &sessão…', '&Save the session…': '&Salvar a sessão…',
    '&Close the selected file': '&Fechar o arquivo selecionado', 'Close &all': 'Fechar &todos',
    '&Export CSV…': '&Exportar CSV…', 'Export the &peaks table…': 'Exportar a tabela de &picos…',
    'Export the &kinetics table…': 'Exportar a tabela de &cinética…',
    'Export each &series to its own CSV…': 'Exportar cada &série em seu próprio CSV…',
    'Export the &map…': 'Exportar o &mapa…', 'Export the fit &results…': 'Exportar os &resultados dos ajustes…',
    '&Save figure…': 'Salvar &figura…', "Save the Map's &series plot…": 'Salvar o gráfico da &série do Mapa…',
    'Figure for &publication…': 'Figura para &publicação…', '&Report (PDF or Excel)…': '&Relatório (PDF ou Excel)…',
    'E&xit': '&Sair', 'Move the λ cursor left': 'Mover o cursor λ para a esquerda',
    'Move the λ cursor right': 'Mover o cursor λ para a direita', '&Reset zoom': '&Restaurar o zoom',
    '&Previous file in the folder': 'Arquivo &anterior da pasta', '&Next file in the folder': '&Próximo arquivo da pasta',
    'Switch light / dark': 'Alternar claro / escuro', '&Kinetics': '&Cinética', '&Map': '&Mapa',
    '&Bands of the selected spectrum…': '&Bandas do espectro selecionado…',
    '&Components (SVD) of the map…': '&Componentes (SVD) do mapa…',
    '&pKa of the map (whole spectrum)…': '&pKa do mapa (espectro inteiro)…',
    '&Arrhenius / Eyring of the kinetics fits…': '&Arrhenius / Eyring dos ajustes cinéticos…',
    'Fluorescence &quantum yield…': '&Rendimento quântico de fluorescência…',
    '&Excitation-emission map (EEM)': '&Mapa excitação-emissão (EEM)',
    '&About / how to use': '&Sobre / como usar', 'Open the &log folder': 'Abrir a pasta de &registros',
    '&Language': '&Idioma',
    # toolbar
    'Open': 'Abrir', 'Folder': 'Pasta', 'Export CSV': 'Exportar CSV', 'Save figure': 'Salvar figura',
    'Kinetics': 'Cinética', 'Map': 'Mapa', 'Main': 'Principal',
    'Add Cary .DSW / .BSW / .csv files (Ctrl+O)': 'Adicionar arquivos Cary .DSW / .BSW / .csv (Ctrl+O)',
    'Add every .DSW file of a folder (Ctrl+Shift+O)': 'Adicionar todos os arquivos .DSW de uma pasta (Ctrl+Shift+O)',
    'Export what the open tab shows: the ticked spectra, or the kinetics table (Ctrl+E)':
        'Exportar o que a aba aberta mostra: os espectros marcados, ou a tabela de cinética (Ctrl+E)',
    'Save the plot of the open tab as PNG / SVG / PDF (Ctrl+S)': 'Salvar o gráfico da aba aberta como PNG / SVG / PDF',
    'Replace the selected file with the previous file of its folder (Ctrl+PgUp)':
        'Trocar o arquivo selecionado pelo anterior da sua pasta (Ctrl+PgUp)',
    'Replace the selected file with the next file of its folder (Ctrl+PgDn)':
        'Trocar o arquivo selecionado pelo próximo da sua pasta (Ctrl+PgDn)',
    'The value at chosen wavelengths against time, pH, ... (Ctrl+K)':
        'O valor em comprimentos de onda escolhidos contra tempo, pH, ... (Ctrl+K)',
    'The spectra of a series as a heat map (Ctrl+M)': 'Os espectros de uma série como mapa de calor (Ctrl+M)',
    'Switch between the light and the dark theme (Ctrl+Shift+L)': 'Alternar entre o tema claro e o escuro (Ctrl+Shift+L)',
    'How to use the program (F1)': 'Como usar o programa (F1)',
    'Show the whole range again, y automatic (F)': 'Mostrar a faixa inteira de novo, y automático (F)',
    # list
    'Spectra': 'Espectros', 'Details': 'Detalhes', 'All': 'Todos', 'None': 'Nenhum', 'Only selected': 'Só os selecionados',
    'Close': 'Fechar', 'Tick every spectrum': 'Marcar todos os espectros', 'Untick every spectrum': 'Desmarcar todos',
    'Tick the selected spectra, untick the rest': 'Marcar os espectros selecionados, desmarcar o resto',
    'Close the selected files (Ctrl+W)': 'Fechar os arquivos selecionados (Ctrl+W)',
    'Hide the cell blanks (Cell1 Blank, …) from plots and tables':
        'Ocultar os brancos das cubetas (Cell1 Blank, …) dos gráficos e tabelas',
    'Select a spectrum to see what the instrument stored with it.':
        'Selecione um espectro para ver o que o equipamento gravou com ele.',
    'Mouse position on the plot': 'Posição do mouse no gráfico',
    # Spectra tab
    'Display': 'Exibição', 'Overlay': 'Sobrepor', 'Normalize': 'Normalizar', 'Stack': 'Empilhar', 'spacing': 'espaçamento',
    'Layout': 'Disposição', 'Panels': 'Painéis', 'One plot': 'Um gráfico', 'Panel per series': 'Painel por série',
    'Baseline': 'Linha de base', 'At λ': 'Em λ', 'Mean over λ₁–λ₂': 'Média em λ₁–λ₂', 'Line λ₁ → λ₂': 'Reta λ₁ → λ₂',
    'Legend': 'Legenda', 'Mask cutoff / scatter': 'Mascarar corte / espalhamento', 'Peaks': 'Picos',
    'prominence': 'proeminência', 'in': 'em', 'Normalise in': 'Normalizar em', 'Isosbestic': 'Isosbésticos',
    'Subtract': 'Subtrair', 'nothing': 'nada', 'the first of each series': 'o primeiro de cada série',
    'the reference spectrum': 'o espectro de referência', 'Smoothing': 'Suavização', 'Off': 'Desligada',
    'Moving average': 'Média móvel', 'Gaussian': 'Gaussiana', 'window': 'janela', 'order': 'ordem',
    'Derivative': 'Derivada', '1st derivative': '1ª derivada', '2nd derivative': '2ª derivada', 'by': 'por',
    'Finite differences': 'Diferenças finitas', 'Wavelength': 'Comprimento de onda', 'Auto Y': 'Y automático',
    'Reset axes': 'Restaurar eixos', 'λ cursor': 'Cursor λ', 'average over': 'média em', 'Bands…': 'Bandas…',
    'Use in kinetics': 'Usar na cinética', 'Spectrum': 'Espectro', 'Type': 'Tipo', 'λmax (nm)': 'λmáx (nm)',
    'Value at λmax': 'Valor em λmáx', 'Value at cursor': 'Valor no cursor', 'Peaks (nm)': 'Picos (nm)',
    'Overlay: every spectrum on its own scale.\nNormalize: each divided by its maximum in the normalise range.\n'
    'Stack: each on its own level above the one before (as in LC viewer).':
        'Sobrepor: cada espectro na sua escala.\nNormalizar: cada um dividido pelo seu máximo na faixa de normalização.\n'
        'Empilhar: cada um no seu nível, acima do anterior (como no LC viewer).',
    'Stack spacing, in heights of the tallest spectrum of its panel (1.1 = no overlap;\nsmaller values make a waterfall)':
        'Espaçamento do empilhamento, em alturas do maior espectro do painel (1,1 = sem sobreposição;\n'
        'valores menores fazem uma cascata)',
    'When UV-vis and fluorescence spectra are both ticked:\nPanels: absorbance above, fluorescence below, on one '
    'wavelength axis.\nOne plot: together, fluorescence on a right-hand axis (Normalize: one scale).\nPanel per series: '
    'each series in its own panel - the cells of a kinetics run, or\nreacao / controle - on one wavelength axis.':
        'Com espectros de UV-vis e de fluorescência marcados:\nPainéis: absorbância em cima, fluorescência embaixo, num '
        'só eixo de comprimento de onda.\nUm gráfico: juntos, a fluorescência num eixo à direita (Normalizar: uma escala).\n'
        'Painel por série: cada série no seu painel - as cubetas de uma cinética, ou\nreacao / controle - num só eixo.',
    'Baseline / drift correction of every spectrum:\nAt λ: subtract the value at λ₁ (a flat offset).\nMean over λ₁–λ₂: '
    'subtract the mean of a flat region (e.g. 700–800 nm): less noisy.\nLine λ₁ → λ₂: subtract the straight line between '
    'the two (a sloping offset from\nscattering or lamp drift), e.g. 350 → 650 nm under a band.':
        'Correção de linha de base / deriva de cada espectro:\nEm λ: subtrai o valor em λ₁ (um deslocamento constante).\n'
        'Média em λ₁–λ₂: subtrai a média de uma região plana (ex. 700–800 nm): menos ruído.\nReta λ₁ → λ₂: subtrai a '
        'reta entre os dois (um deslocamento inclinado por\nespalhamento ou deriva da lâmpada), ex. 350 → 650 nm sob uma banda.',
    'λ₁': 'λ₁', 'λ₂ (mean over / line)': 'λ₂ (média / reta)',
    'Mark the peaks (and list them in the table) inside the search range':
        'Marcar os picos (e listá-los na tabela) dentro da faixa de busca',
    "A peak must stand out by this share of the spectrum's height in the search range":
        'Um pico precisa se destacar por esta fração da altura do espectro na faixa de busca',
    'Peak search range (also for λmax): below ~250 nm the solvent usually takes over':
        'Faixa de busca de picos (também para λmáx): abaixo de ~250 nm o solvente costuma dominar',
    'Normalize mode: each spectrum is divided by its maximum inside this range':
        'Modo Normalizar: cada espectro é dividido pelo seu máximo dentro desta faixa',
    'Mark the isosbestic points of each series: wavelengths where (nearly) all its spectra cross\nthe first one - one '
    'form turning into another with no third. Overlay / Normalize only.':
        'Marcar os pontos isosbésticos de cada série: comprimentos de onda onde (quase) todos os espectros cruzam\n'
        'o primeiro - uma forma virando outra sem uma terceira. Só em Sobrepor / Normalizar.',
    'Difference spectra: subtract the first spectrum of each series (what appears / goes\naway), or a reference '
    'spectrum (right-click a spectrum in the list > Use as reference)':
        'Espectros de diferença: subtrair o primeiro espectro de cada série (o que aparece / some),\nou um espectro de '
        'referência (botão direito num espectro da lista > Usar como referência)',
    'Leave out what is not the sample\'s spectrum, drawn faintly and not used for λmax,\npeaks, kinetics, the scale or '
    'the exported spectra:\nUV-vis: the solvent cutoff (the instrument reads 10 there, or jumps about);\nfluorescence: '
    'scattered excitation light at Ex and 2 × Ex (± both slits),\nand readings at the detector ceiling (1000 a.u.).':
        'Deixar de fora o que não é espectro da amostra, desenhado em tom claro e não usado para λmáx,\npicos, cinética, '
        'escala ou espectros exportados:\nUV-vis: o corte do solvente (o equipamento lê 10 ali, ou oscila);\n'
        'fluorescência: luz de excitação espalhada em Ex e 2 × Ex (± as duas fendas),\ne leituras no teto do detector '
        '(1000 u.a.).',
    'Savitzky-Golay: a polynomial fitted in a moving window (keeps band shapes).\nMoving average: the mean of the window. '
    'Gaussian: a weighted mean of width σ.':
        'Savitzky-Golay: um polinômio ajustado numa janela móvel (preserva a forma das bandas).\nMédia móvel: a média da '
        'janela. Gaussiana: uma média ponderada de largura σ.',
    'Window in points (odd; about 1 nm each): Savitzky-Golay, moving average and the\nSavitzky-Golay derivative. '
    'Wider = smoother, but narrow bands flatten.':
        'Janela em pontos (ímpar; cerca de 1 nm cada): Savitzky-Golay, média móvel e a\nderivada de Savitzky-Golay. '
        'Mais larga = mais suave, mas bandas estreitas achatam.',
    'Savitzky-Golay polynomial order (2-4 usual; at least the derivative order)':
        'Ordem do polinômio de Savitzky-Golay (2-4 é o usual; pelo menos a ordem da derivada)',
    'Gaussian smoothing width σ (nm)': 'Largura σ da suavização gaussiana (nm)',
    'dy/dλ or d²y/dλ² of every spectrum (after the smoothing). On a 2nd derivative the bands\nare minima: they are '
    'what the peak marks and λmax show.':
        'dy/dλ ou d²y/dλ² de cada espectro (depois da suavização). Na 2ª derivada as bandas\nsão mínimos: são eles que '
        'as marcas de pico e o λmáx mostram.',
    'Savitzky-Golay: the derivative of the window polynomial (smooths as it goes).\nFinite differences: point to point '
    '(noisy: smooth first).':
        'Savitzky-Golay: a derivada do polinômio da janela (suaviza ao mesmo tempo).\nDiferenças finitas: ponto a ponto '
        '(ruidosa: suavize antes).',
    'The wavelength range shown: drag the ends, or the band to move it; or type the limits':
        'A faixa de comprimento de onda mostrada: arraste as pontas, ou a faixa para movê-la; ou digite os limites',
    'The absorbance (or intensity) range shown; moving it switches Auto Y off':
        'A faixa de absorbância (ou intensidade) mostrada; movê-la desliga o Y automático',
    'Y follows the spectra shown (switched off by moving the Y slider or zooming y)':
        'O Y acompanha os espectros mostrados (desliga ao mover o controle Y ou dar zoom em y)',
    'Which panel the Y slider sets': 'Qual painel o controle Y ajusta',
    'The whole wavelength range, automatic Y (F)': 'A faixa inteira de comprimento de onda, Y automático (F)',
    'Click the plot to place it; Ctrl+Left / Ctrl+Right move it by 1 nm; 0 = off':
        'Clique no gráfico para posicioná-lo; Ctrl+Esquerda / Ctrl+Direita movem 1 nm; 0 = desligado',
    'Move the λ cursor (0.5 nm steps); the table follows': 'Mover o cursor λ (passos de 0,5 nm); a tabela acompanha',
    '0 = the value at the cursor (interpolated); otherwise the mean over this width':
        '0 = o valor no cursor (interpolado); senão, a média nesta largura',
    'Fit the selected spectrum (in the list) as a sum of Gaussian / Lorentzian bands':
        'Ajustar o espectro selecionado (na lista) como soma de bandas gaussianas / lorentzianas',
    'Add the cursor wavelength to the Kinetics tab (plot, fit) and open it':
        'Adicionar o comprimento de onda do cursor à aba Cinética (gráfico, ajuste) e abri-la',
    'λ cursor (click the spectra plot to move it)': 'Cursor λ (clique no gráfico de espectros para movê-lo)',
    # Kinetics tab
    'Wavelengths (nm)': 'Comprimentos de onda (nm)', 'choose, e.g. 450, 520': 'escolha, ex. 450, 520',
    'x from': 'x a partir de', 'only from': 'só de', 'to': 'até', 'Lines': 'Linhas', 'A / A₀': 'A / A₀',
    'As concentration': 'Como concentração', 'Path length l': 'Caminho óptico l', 'Fit': 'Ajuste',
    'Arrhenius / Eyring…': 'Arrhenius / Eyring…', 'Data': 'Dados', 'Fit results': 'Resultados dos ajustes',
    'Series': 'Série', 'each its own': 'cada um o seu', 'shared': 'compartilhado',
    'First order (exponential)': 'Primeira ordem (exponencial)', 'First order, no offset': 'Primeira ordem, sem deslocamento',
    'Two exponentials': 'Duas exponenciais', 'Second order': 'Segunda ordem', 'Linear (zero order)': 'Linear (ordem zero)',
    'Titration (pKa)': 'Titulação (pKa)', 'Titration, two pKa': 'Titulação, dois pKa', 'k and C': 'k e C',
    'Time - automatic': 'Tempo - automático', 'Time - kinetics run (.BSK [Time])': 'Tempo - corrida de cinética (.BSK [Time])',
    'Time - file name (…_t30min)': 'Tempo - nome do arquivo (…_t30min)',
    'Time - scan name (controle_50), else file name': 'Tempo - nome do espectro (controle_50), senão do arquivo',
    'Time - collection time': 'Tempo - hora da coleta', 'pH - scan name (7.2), else file name (…_pH7, ph_2-2)':
        'pH - nome do espectro (7.2), senão do arquivo (…_pH7, ph_2-2)',
    'Excitation wavelength': 'Comprimento de onda de excitação', 'Emission wavelength': 'Comprimento de onda de emissão',
    'The scan name as a number (7.2, 0.25, …)': 'O nome do espectro como número (7.2, 0.25, …)',
    'Number after a text (type it)': 'Número depois de um texto (digite-o)', 'Order in the list': 'Ordem na lista',
    'text, e.g. Ex': 'texto, ex. Ex',
    'One or more, separated by commas or spaces, e.g. "420, 535" - or click the spectra and\npress "Use in kinetics" '
    'under them':
        'Um ou mais, separados por vírgulas ou espaços, ex. "420, 535" - ou clique nos espectros e\naperte "Usar na '
        'cinética" embaixo deles',
    'What the spectra of a series are plotted against:\ntime from the file name (…_t30min), the scan name '
    '(controle_50) or the collection time;\npH from the file name (…_pH7); the excitation / emission wavelength of '
    'fluorescence scans;\nthe number after a text you type (e.g. "Ex" in …_Ex445_…, "c" in …_c50); or the list order.':
        'Contra o que os espectros de uma série são plotados:\ntempo do nome do arquivo (…_t30min), do nome do espectro '
        '(controle_50) ou da hora da coleta;\npH do nome do arquivo (…_pH7); o comprimento de onda de excitação / emissão '
        'da fluorescência;\no número depois de um texto que você digita (ex. "Ex" em …_Ex445_…, "c" em …_c50); ou a ordem '
        'na lista.',
    'The number right after this text in the file name (else the scan name) is the value':
        'O número logo depois deste texto no nome do arquivo (senão no nome do espectro) é o valor',
    'Only the spectra whose x (time, pH, ...) is at least this; empty: from the first':
        'Só os espectros cujo x (tempo, pH, ...) é pelo menos isto; vazio: desde o primeiro',
    'Only the spectra whose x is at most this; empty: to the last':
        'Só os espectros cujo x é no máximo isto; vazio: até o último',
    'Divide by the first point of each series': 'Dividir pelo primeiro ponto de cada série',
    'Plot (and fit) c = A / (ε·l) in µM instead of the absorbance (Beer-Lambert)':
        'Plotar (e ajustar) c = A / (ε·l) em µM em vez da absorbância (Beer-Lambert)',
    'Molar absorption coefficient ε at the chosen wavelength':
        'Coeficiente de absorção molar ε no comprimento de onda escolhido',
    'Fit each series to the model and draw the fitted curve (dashed)':
        'Ajustar cada série ao modelo e desenhar a curva ajustada (tracejada)',
    'Fit from this x (empty: from the first point)': 'Ajustar a partir deste x (vazio: desde o primeiro ponto)',
    'Fit up to this x (empty: to the last point)': 'Ajustar até este x (vazio: até o último ponto)',
    'Global fit: fit all the series at once with this parameter common to them - one rate for\nevery cell, one pKa for '
    'every wavelength. "each its own" fits every series alone.':
        'Ajuste global: ajustar todas as séries de uma vez com este parâmetro em comum - uma constante para\ntodas as '
        'cubetas, um pKa para todos os comprimentos de onda. "cada um o seu" ajusta cada série sozinha.',
    'The fitted rate of each series against the temperature you type: Ea, A, ΔH‡, ΔS‡, ΔG‡':
        'A constante ajustada de cada série contra a temperatura que você digita: Ea, A, ΔH‡, ΔS‡, ΔG‡',
    'Uses the ticked spectra and the display options of the Spectra tab (smooth, zero, normalise).':
        'Usa os espectros marcados e as opções de exibição da aba Espectros (suavização, zero, normalização).',
    # Map tab
    'up:': 'para cima:', 'Colours': 'Cores', 'Full range': 'Faixa inteira', 'Robust (1–99 %)': 'Robusta (1–99 %)',
    'Symmetric around 0': 'Simétrica em torno de 0', 'Logarithmic': 'Logarítmica', 'Between spectra': 'Entre espectros',
    'Steps': 'Degraus', 'Interpolated': 'Interpolado', 'Contours': 'Contornos', 'minus first': 'menos o primeiro',
    'Components (SVD)…': 'Componentes (SVD)…', 'pKa (whole spectrum)…': 'pKa (espectro inteiro)…',
    'At the selected wavelength': 'No comprimento de onda selecionado',
    'Which ticked spectra make the map: one kind (UV-vis or fluorescence) and, in multi-cell\nruns, one series '
    '(reacao, controle, ...)':
        'Quais espectros marcados formam o mapa: um tipo (UV-vis ou fluorescência) e, em corridas\ncom várias cubetas, '
        'uma série (reacao, controle, ...)',
    'Over the peak range of the Spectra tab. Full range: lowest to highest value. Robust: without\nthe 1 % extremes at '
    'both ends (a spike, a mask edge). Symmetric: robust, zero in the middle\n(for derivatives, with RdBu_r or '
    'coolwarm). Logarithmic: weak and strong bands together\n(fluorescence, EEM; from 1/1000 of the highest value).':
        'Na faixa de picos da aba Espectros. Faixa inteira: do menor ao maior valor. Robusta: sem\nos extremos de 1 % nas '
        'duas pontas (um pico espúrio, a borda de uma máscara). Simétrica: robusta, zero no meio\n(para derivadas, com '
        'RdBu_r ou coolwarm). Logarítmica: bandas fracas e fortes juntas\n(fluorescência, EEM; desde 1/1000 do maior '
        'valor).',
    'Steps: each spectrum is a band of the map. Interpolated: smooth between neighbours.':
        'Degraus: cada espectro é uma faixa do mapa. Interpolado: suave entre vizinhos.',
    'Contour lines over the map (as in EEM plots)': 'Curvas de nível sobre o mapa (como em gráficos EEM)',
    'Difference map: every spectrum minus the first of the series':
        'Mapa de diferença: cada espectro menos o primeiro da série',
    'Singular value decomposition of the map: how many species, their spectra and their profiles':
        'Decomposição em valores singulares do mapa: quantas espécies, seus espectros e seus perfis',
    'pKa from all the wavelengths of a titration at once (the map should run up the pH)':
        'pKa a partir de todos os comprimentos de onda de uma titulação de uma vez (o mapa deve subir no pH)',
    'Uses the ticked spectra and the display options of the Spectra tab (smoothing, derivative, zero, normalise, '
    'masking). Click the map; Up / Down and Left / Right step.':
        'Usa os espectros marcados e as opções de exibição da aba Espectros (suavização, derivada, zero, normalização, '
        'máscara). Clique no mapa; Cima / Baixo e Esquerda / Direita andam um passo.',
    'The selected wavelength (Left / Right on the map)': 'O comprimento de onda selecionado (Esquerda / Direita no mapa)',
    'The selected spectrum: the moment, pH, ... of the series (Up / Down on the map)':
        'O espectro selecionado: o instante, pH, ... da série (Cima / Baixo no mapa)',
    # dialogs
    'Bands': 'Bandas', 'shape': 'forma', 'in energy (cm⁻¹)': 'em energia (cm⁻¹)', 'baseline': 'linha de base',
    'range': 'faixa', 'constant': 'constante', 'sloping line': 'reta inclinada', 'none': 'nenhuma', 'Lorentzian': 'Lorentziana',
    'Export CSV…': 'Exportar CSV…', 'Band': 'Banda', 'centre (nm)': 'centro (nm)', 'centre (cm⁻¹)': 'centro (cm⁻¹)',
    'height': 'altura', 'area': 'área', 'share (%)': 'fração (%)',
    'Absorption bands are symmetric in energy, not in wavelength: fit them on a wavenumber axis\n(the results are given '
    'back in nm too)':
        'Bandas de absorção são simétricas em energia, não em comprimento de onda: ajuste-as num eixo de número de onda\n'
        '(os resultados voltam em nm também)',
    'Components shown': 'Componentes mostrados', 'wavelengths': 'comprimentos de onda', 'pH from': 'pH de',
    'How many protonation steps: 1 pKa = 2 forms, 2 pKa = 3 forms, ...':
        'Quantas etapas de protonação: 1 pKa = 2 formas, 2 pKa = 3 formas, ...',
    "Every spectrum as a mix of the forms in the proportions the pKa give; all wavelengths at once. Check the forms' "
    "spectra and the residuals; leave out points measured apart.":
        'Cada espectro como mistura das formas nas proporções que os pKa dão; todos os comprimentos de onda de uma vez. '
        'Confira os espectros das formas e os resíduos; deixe de fora pontos medidos à parte.',
    'Rates against temperature: Arrhenius / Eyring': 'Constantes contra a temperatura: Arrhenius / Eyring',
    'Use': 'Usar', 'Rate': 'Constante', 'Copy results': 'Copiar resultados',
    'The rate constant of each fitted series (per min). Type the temperature of each (°C); untick a series to leave it '
    'out. Eyring uses k in s⁻¹.':
        'A constante de velocidade de cada série ajustada (por min). Digite a temperatura de cada uma (°C); desmarque uma '
        'série para deixá-la de fora. Eyring usa k em s⁻¹.',
    'Fluorescence quantum yield': 'Rendimento quântico de fluorescência', 'Standard': 'Padrão', 'Φ standard': 'Φ do padrão',
    'its solvent': 'seu solvente', 'Emission from': 'Emissão de', 'Sample solvent': 'Solvente da amostra',
    'Light absorbed as 1 − 10⁻ᴬ': 'Luz absorvida como 1 − 10⁻ᴬ', 'Solution': 'Solução', 'Emission spectrum': 'Espectro de emissão',
    'Absorbance from': 'Absorbância de', 'A at Ex': 'A em Ex', 'Integrated emission': 'Emissão integrada',
    'Add a solution': 'Adicionar uma solução', 'Remove the selected': 'Remover a selecionada', 'Other': 'Outro',
    'Other (type Φ and n)': 'Outro (digite Φ e n)', 'Water': 'Água', 'Methanol': 'Metanol', 'Ethanol': 'Etanol',
    'Acetonitrile': 'Acetonitrila', 'Ethyl acetate': 'Acetato de etila', 'Acetone': 'Acetona',
    'Dichloromethane': 'Diclorometano', 'Chloroform': 'Clorofórmio', 'Toluene': 'Tolueno', 'Cyclohexane': 'Ciclo-hexano',
    'Quinine sulfate, 0.5 M H₂SO₄': 'Sulfato de quinina, 0,5 M H₂SO₄', 'Quinine sulfate, 0.1 M HClO₄': 'Sulfato de quinina, 0,1 M HClO₄',
    'Fluorescein, 0.1 M NaOH': 'Fluoresceína, 0,1 M NaOH', 'Rhodamine 6G, ethanol': 'Rodamina 6G, etanol',
    'Rhodamine 101, ethanol': 'Rodamina 101, etanol', 'Cresyl violet, methanol': 'Violeta de cresila, metanol',
    'Coumarin 153, ethanol': 'Cumarina 153, etanol',
    'Literature values (Brouwer, Pure Appl. Chem. 2011); use the value your lab uses':
        'Valores da literatura (Brouwer, Pure Appl. Chem. 2011); use o valor que seu laboratório usa',
    'Instead of A itself: more exact when the absorbances are not all small\n(keep them below 0.1 anyway: inner filter)':
        'Em vez do próprio A: mais exato quando as absorbâncias não são todas pequenas\n(mantenha abaixo de 0,1 de '
        'qualquer forma: filtro interno)',
    'Needs at least one sample and one standard (set the Solution column).':
        'Precisa de pelo menos uma amostra e um padrão (defina a coluna Solução).',
    'Figure for publication': 'Figura para publicação', 'Plots': 'Gráficos', 'Columns': 'Colunas', 'Journal': 'Revista',
    'Width': 'Largura', 'Height': 'Altura', 'Font': 'Fonte', 'Line width': 'Espessura das linhas', 'Grid lines': 'Grade',
    'Panel letters': 'Letras dos painéis', 'Resolution (dpi)': 'Resolução (dpi)', 'Save…': 'Salvar…', 'Custom': 'Personalizado',
    'Plots side by side (the rest go below)': 'Gráficos lado a lado (o resto vai embaixo)',
    'Letters on the panels of a figure with several plots': 'Letras nos painéis de uma figura com vários gráficos',
    'For PNG / TIFF (and the map inside SVG / PDF, which stays an image)':
        'Para PNG / TIFF (e o mapa dentro de SVG / PDF, que continua imagem)',
    'Each plot is drawn as on screen (zoom, options, ticked spectra), in the light theme. Journals ask for 7-9 pt text '
    'at the printed size; SVG / PDF / EPS stay sharp at any size.':
        'Cada gráfico é desenhado como na tela (zoom, opções, espectros marcados), no tema claro. Revistas pedem texto de '
        '7-9 pt no tamanho impresso; SVG / PDF / EPS ficam nítidos em qualquer tamanho.',
    'ACS · single column (82.5 mm)': 'ACS · uma coluna (82,5 mm)', 'ACS · double column (177.8 mm)': 'ACS · duas colunas (177,8 mm)',
    'RSC · single column (83 mm)': 'RSC · uma coluna (83 mm)', 'RSC · double column (171 mm)': 'RSC · duas colunas (171 mm)',
    'Elsevier · single column (90 mm)': 'Elsevier · uma coluna (90 mm)', 'Elsevier · 1.5 column (140 mm)': 'Elsevier · 1,5 coluna (140 mm)',
    'Elsevier · double column (190 mm)': 'Elsevier · duas colunas (190 mm)', 'Nature · single column (89 mm)': 'Nature · uma coluna (89 mm)',
    'Nature · double column (183 mm)': 'Nature · duas colunas (183 mm)', 'Springer · single column (84 mm)': 'Springer · uma coluna (84 mm)',
    'Springer · double column (174 mm)': 'Springer · duas colunas (174 mm)', 'Slide 16:9 (254 mm)': 'Slide 16:9 (254 mm)',
    # table headings set as the tables fill
    'File': 'Arquivo', 'Collected': 'Coletado', 'Model': 'Modelo', 'Formula': 'Fórmula', 'Parameter': 'Parâmetro',
    'Value': 'Valor', 'Error': 'Erro', 'Points': 'Pontos', 'Plot': 'Gráfico', 'Shared': 'Compartilhado',
}
# window titles that end with a name
PREFIXES = {'Value at cursor': 'Valor no cursor', 'Bands of ': 'Bandas de ', 'Components (SVD) of ': 'Componentes (SVD) de ', 'pKa of ': 'pKa de ',
            'Colour of ': 'Cor de '}


def language():
    return str(theme.settings().value('language', 'en'))


def set_language(lang):
    theme.settings().setValue('language', lang)
    for w in QtWidgets.QApplication.topLevelWidgets():
        apply(w, lang)


def tr(text, lang=None):
    """text in the language (English when there is no translation)."""
    if (lang or language()) != 'pt' or not text:
        return text
    if text in PT:
        return PT[text]
    for en, pt in PREFIXES.items():
        if text.startswith(en):
            return pt + text[len(en):]
    return text


def _swap(obj, field, get, put, lang):
    """Show field of obj in lang, remembering its English text (and noticing when the program has changed it)."""
    store = obj.property(_KEY) or {}
    cur = get()
    if not cur:
        return
    en, shown = store.get(field, (None, None))
    if en is None or cur != shown:                         # first time, or the program set a new (English) text
        en = cur
    new = tr(en, lang)
    if new != cur:
        put(new)
    store[field] = (en, new)
    obj.setProperty(_KEY, store)


def apply(root, lang=None):
    """Translate root (a window) and everything in it."""
    lang = lang or language()
    widgets = [root] + root.findChildren(QtWidgets.QWidget)
    for w in widgets:
        _swap(w, 'tip', w.toolTip, w.setToolTip, lang)
        if w.isWindow():
            _swap(w, 'title', w.windowTitle, w.setWindowTitle, lang)
        if isinstance(w, (QtWidgets.QLabel, QtWidgets.QAbstractButton)):
            _swap(w, 'text', w.text, w.setText, lang)
        if isinstance(w, QtWidgets.QGroupBox):
            _swap(w, 'gtitle', w.title, w.setTitle, lang)
        if isinstance(w, QtWidgets.QComboBox):
            for i in range(w.count()):
                _swap(w, f'item{i}', lambda i=i: w.itemText(i), lambda t, i=i: w.setItemText(i, t), lang)
        if isinstance(w, (QtWidgets.QLineEdit, QtWidgets.QPlainTextEdit)):
            _swap(w, 'ph', w.placeholderText, w.setPlaceholderText, lang)
        if isinstance(w, QtWidgets.QTabWidget):
            for i in range(w.count()):
                _swap(w, f'tab{i}', lambda i=i: w.tabText(i), lambda t, i=i: w.setTabText(i, t), lang)
        if isinstance(w, QtWidgets.QTableWidget):
            for i in range(w.columnCount()):
                it = w.horizontalHeaderItem(i)
                if it is not None:
                    _swap(w, f'col{i}', it.text, it.setText, lang)
        if isinstance(w, QtWidgets.QMenu):
            _swap(w, 'mtitle', w.title, w.setTitle, lang)
        for a in w.actions():
            _swap(a, 'text', a.text, a.setText, lang)
            _swap(a, 'tip', a.toolTip, a.setToolTip, lang)
    if isinstance(root, QtWidgets.QMainWindow):
        for a in root.menuBar().actions():
            _swap(a, 'text', a.text, a.setText, lang)


def add_menu(win, menu):
    """View > Language: English / Português."""
    sub = menu.addMenu('&Language')
    actions = {}
    for k, name in LANGUAGES:
        a = sub.addAction(name); a.setCheckable(True); a.setChecked(language() == k)
        a.triggered.connect(lambda _c=False, k=k: (set_language(k), [b.setChecked(kk == k) for kk, b in actions.items()]))
        actions[k] = a
    sub.language_actions = actions
    return sub
