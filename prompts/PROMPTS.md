# Registro de prompts de IA

A disciplina de Autômatos Celulares pede o texto dos prompts usados. Este arquivo registra, em ordem e com data, cada pedido feito ao Claude (Anthropic) neste trabalho, copiado literalmente, com uma linha sobre o que foi feito.

## Prompt 1 (17/12/2026)

> Agora, vamos começar o planejamento para a disciplina de automatos, quero partir do 0, o que nós precisamos fazer?
> Pegar um tema, o que vamos fazer, salvar os prompts e etc...

O que foi feito: levantamento das exigências da disciplina (prazo, formato *Scientific Reports* ou *Science*, 2 a 6 páginas, GitHub e prompts) e proposta de tema: autômato celular epidêmico com dimensão de similaridade.

## Prompt 2 (17/12/2026)

> Não vamos seguir esse cronograma assim não, vamos por etapas. Sem datas.
> Pode ser um automato epidemico com dimensão de similaridade sim, vai ser só para a disciplina de automatos. Monte o cronograma, o que estamos fazendo e para o que e com base nisso vou elaborar os prompts para cada etapa para irmos trabalhando com o que for gerado a cada etapa.
> Eu irei trocar de chat também.https://github.com/ledrods/estudo-automatos-celulares.git
> lembre do tamanho do paper, daquela questão de linha de pesquisa/raciocinio para não adiantar as coisas, as regras de texto que eu mandei e etc...

O que foi feito: plano por etapas, sem datas, em `PLANO.md`; regras do projeto em `CLAUDE.md`; este registro de prompts.

## Prompt 3 (17/12/2026)

> https://github.com/ledrods/estudo-automatos-celulares.git
>
> Etapa 0 do PLANO.md.
>
> Vamos concluir a base do repositório antes de partir para o código dos modelos. Por favor:
>
> Leia o CLAUDE.md, o PLANO.md e o prompts/PROMPTS.md para garantir que está alinhado com as regras.
>
> Crie a estrutura de pastas prevista no plano (separando o que é código, testes, dados/saídas, figuras e texto/artigo).
>
> Crie o requirements.txt apenas com as dependências essenciais do projeto (sem pacotes extras que não vamos usar agora).
>
> Configure/valide o ambiente Python local.
>
> Registre este prompt literalmente em prompts/PROMPTS.md.
>
> Não avance para a Etapa 1 ainda, não escreva texto de artigo nem código de simulação. Ao terminar, me mostre a árvore de diretórios e o que foi feito para eu validar antes de seguirmos.
>
> Quero fazer a entrega para a disciplina de automatos celulares
> https://docs.google.com/spreadsheets/d/1sknWWiWxjLatCxgavyoqs6H8Kow0Qj1joz2oIvO-kGQ/edit?gid=0#gid=0

O que foi feito: Etapa 0. Pastas `src/`, `testes/`, `figuras/`, `resultados/`, `notas/` e `artigo/`; `requirements.txt` com numpy, scipy, matplotlib e pytest em versões fixas; `.gitignore` do ambiente local; ambiente validado com Python 3.13 (`pip install -r requirements.txt` sem erro e importação de cada pacote).
