'use strict'
const byId=id=>document.getElementById(id)
const rows=window.pancreasRows
const query=new URLSearchParams(location.search)
let german=(query.get('lang')||navigator.language).toLowerCase().startsWith('de')
const t=(a,b)=>german?b:a
const num=(n,d=1)=>n.toLocaleString(german?'de-DE':'en-US',{maximumFractionDigits:d})
const configs=[['HPA',3],['GTEx',5],['Geneformer',9],['Gland ratio',12],['Bulk neighbours',13],['Geneformer 316M',14]]
const state={tissue:3,size:25,cut:2,ref:6,method:3,search:'',only:false}
const name=i=>[t('Pancreas · HPA','Pankreas · HPA'),t('Pancreas · GTEx','Pankreas · GTEx'),'Geneformer 104M',t('Pituitary / salivary','Hypophyse / Speichel'),t('Bulk neighbours','Bulk-Ähnlichkeit'),'Geneformer 316M'][i]
const link=(url,copy)=>'<a target="_blank" rel="noopener" href="'+url+'">'+copy+' ↗</a>'
function pool(){
 return rows.filter(r=>r[state.tissue]>=1&&r[state.ref]!=null)
}
function tag(r){
 const [islet,acinar,duct]=r.slice(state.ref,state.ref+3)
 const factor=state.cut
 if(islet>=10&&islet>=factor*Math.max(acinar,duct))return 0
 if(acinar>=10&&acinar>=factor*Math.max(islet,duct))return 1
 return 2
}
function rank(arr,i){
 const k=configs[i][1]
 return [...arr].sort((a,b)=>b[k]-a[k]||(a[1]<b[1]?-1:1))
}
function summary(arr,i){
 const shortlist=rank(arr,i).slice(0,state.size)
 return [0,1,2].map(j=>shortlist.filter(r=>tag(r)===j).length)
}
function table(){
 const genes=rank(pool(),state.method).slice(0,state.size).map((r,i)=>[r,i+1]).filter(([r])=>(!state.only||!tag(r))&&
 (r[0]+' '+r[1]).toLowerCase().includes(state.search.toLowerCase().trim()))
 const c=configs[state.method][1], labels=[t('Islet','Insel'),t('Acinar','Azinär'),t('Other','Sonstige')]
 byId('shortlist').innerHTML='<div class="scroll"><table><thead><tr>'+['#',t('Gene','Gen'),t('Score','Wert'),'HPA nTPM',t('Islet','Insel'),t('Acinar','Azinär'),t('Duct','Gang'),t('Class','Gruppe')].map(x=>'<th scope="col">'+x+'</th>').join('')+'</tr></thead><tbody>'+genes.map(([r,i])=>'<tr><td>'+i+'</td><td>'+link('https://www.proteinatlas.org/'+r[1]+'-'+encodeURIComponent(r[0])+'/single%2Bcell',r[0])+'</td><td>'+num(r[c],5)+'</td><td>'+num(r[2])+'</td>'+r.slice(state.ref,state.ref+3).map(v=>'<td>'+num(v)+'</td>').join('')+'<td>'+(tag(r)===0?'<b>'+labels[0]+'</b>':labels[tag(r)])+'</td></tr>').join('')+'</tbody></table></div><p class="fine">'+genes.length+' / '+state.size+' · '+t('Rank within this shortlist. HPA nTPM is whole pancreas. Cell values are ','Rang in dieser Liste. HPA nTPM bezieht sich auf das gesamte Pankreas. Zellwerte in ')+(state.ref===6?'nCPM.':'nTPM (HPA v23).')+' '+t('Select a symbol to open the current atlas.','Ein Klick auf das Symbol öffnet den aktuellen Atlas.')+'</p>'
}
function update(){
 const genes=pool(),n=genes.filter(r=>tag(r)===0).length
 const counts=configs.map((_,i)=>summary(genes,i))
 const best=Math.max(...counts.map(a=>a[0]))
 const winner=counts.map((a,i)=>a[0]===best?name(i):'').filter(Boolean).join(' / ')
 byId('pool').textContent=genes.length+' '+t('genes','Gene')+' · '+n+' '+t('islet hits','Inseltreffer')+' · '+t('random expectation','zufällig erwartet')+' '+num(n*state.size/genes.length,2)+' / '+state.size
 byId('ranks').innerHTML=counts.map((a,i)=>'<button aria-pressed="'+(i===state.method)+'" data-order="'+i+'" aria-label="'+name(i)+': '+a.join(', ')+'"><span>'+name(i)+'</span><div class="track">'+a.map(v=>'<i style="width:'+100*v/state.size+'%"></i>').join('')+'</div><strong>'+a[0]+' / '+state.size+'</strong></button>').join('')
 byId('answer').textContent=(best?winner+' · '+best+' / '+state.size:t('No hits','Keine Treffer'))+' — '+t('Geneformer 104M finds ','Geneformer 104M findet ')+counts[2][0]+t(' islet hits. HPA tissue specificity alone finds ',' Inseltreffer. Die HPA-Geweberangliste allein liefert ')+counts[0][0]+'.'
 byId('which').textContent=name(state.method)+' · Top '+state.size
 byId('definition').textContent=t('Islet hits require ≥10 expression units and at least '+state.cut+'× the higher of acinar and duct expression. The same rule with acinar first defines the orange segment. Grey includes ducts, mixed and weak signals.','Für einen Treffer muss der Inselwert mindestens 10 Einheiten und das '+state.cut+'-Fache des höheren Werts aus Azinus und Gang erreichen. Analog gilt Orange für Azinus. Grau umfasst Gangzellen, gemischte und schwache Signale.')
 table()
}
function mount(){
 document.documentElement.lang=german?'de':'en'
 byId('en').setAttribute('aria-pressed',String(!german))
 byId('de').setAttribute('aria-pressed',String(german))
 const integrated=document.body.dataset.portfolio==='yes'
 const homeUrl=integrated?'../index.html?lang='+document.documentElement.lang:'./index.html?lang='+document.documentElement.lang
 document.querySelector('.home').href=homeUrl
 byId('contact').textContent=!integrated?t('Methods ↓','Methoden ↓'):t('Discuss my dataset ↗','Datensatz besprechen ↗')
 byId('contact').href=integrated?homeUrl+'#call':'methods.md'
 const choice=(key,label,options)=>'<label>'+label+'<select id="'+key+'">'+options.map(([v,x])=>'<option value="'+v+'" '+(state[key]==v?'selected':'')+'>'+x+'</option>').join('')+'</select></label>'
 document.title=t('The pancreas shortlist','Die Pankreas-Genliste')+' | Gwang-Jin Kim'
 byId('case').innerHTML=`
 <div class="k">${t('Original analysis · Bulk RNA-seq and scRNA-seq','Eigene Analyse · Bulk-RNA-seq und scRNA-seq')}</div>
 <h1>${t('Can whole-pancreas RNA <em>point to islet cells?</em>','Verrät die RNA des Pankreas, <em>welche Gene Inselzellen prägen?</em>')}</h1>
 <p class="lead">${t('In the Human Protein Atlas, the 25 most pancreas-specific candidates include 20 genes that favour digestive acinar cells and none that favour islet cells. A pituitary-to-salivary ratio finds six islet hits. Each Geneformer model finds three. Switch to ten genes and the smaller model leads.','Von den 25 pankreasspezifischsten Kandidaten im Human Protein Atlas zeigen 20 ein azinäres Profil und keiner ein Inselprofil. Der Vergleich von Hypophyse und Speicheldrüse ergibt sechs Inseltreffer, beide Geneformer-Modelle jeweils drei. Bei zehn Plätzen führt das kleinere Modell.')}</p>
 <div class="panel">
 ${choice('tissue',t('Bulk candidate pool','Bulk-Vorauswahl'),[[3,'HPA · 40 '+t('tissues','Gewebe')],[5,'GTEx · 28 '+t('tissues','Gewebe')]])}
 ${choice('size',t('Shortlist size','Anzahl Gene'),[10,25,50,100].map(n=>[n,'Top '+n]))}
 ${choice('ref',t('Single-cell reference','Einzelzellreferenz'),[[6,'HPA · GSE221237'],[15,'HPA v23']])}
 ${choice('cut',t('Minimum contrast','Mindestverhältnis'),[[2,'2×'],[5,'5×']])}
 </div>
 <section class="chart">
 <div class="line"><h3>${t('Islet hits per shortlist','Inseltreffer pro Liste')}</h3><span class="tag" id="pool"></span></div>
 <div class="lanes" id="ranks"></div>
 <div class="key"><i></i>${t('Islet','Insel')}<i></i>${t('Acinar','Azinär')}<i></i>${t('Other','Sonstige')}</div>
 <div class="answer" aria-live="polite"><h3 id="answer"></h3><p class="fine" id="definition"></p></div>
 </section>
 <div class="story"><article><h3>${t('Why two other glands?','Warum zwei andere Drüsen?')}</h3><p>${t('The pancreas contains both hormone-producing islets and digestive enzyme-producing acinar cells. I used the pituitary as an endocrine reference and the salivary gland as an exocrine reference. Their expression ratio gives a second way to rank the same list. This choice was exploratory.','Das Pankreas enthält hormonbildende Inselzellen und Verdauungsenzyme produzierende Azinuszellen. Als endokrine Referenz wählte ich die Hypophyse, als exokrine die Speicheldrüse. Ihr Verhältnis ergibt eine zweite Rangfolge. Die Auswahl war explorativ.')}</p></article>
 <article><h3>${t('Where the result changes','Wann das Ergebnis kippt')}</h3><p>${t('With the default pool, Geneformer 104M leads at 10, the ratio at 25 and the conventional tissue profile at 50. Switch to GTEx candidates to see how much the starting list matters. Only nine genes there pass the default islet rule.','In der HPA-Auswahl führt Geneformer 104M bei 10, das Verhältnis bei 25 und das klassische Gewebeprofil bei 50 Genen. In der GTEx-Auswahl erfüllen insgesamt nur neun Gene die Standardregel für Inselzellen.')}</p></article></div>
 <h2>${t('Inspect the individual genes','Die einzelnen Gene prüfen')}</h2>
 <p class="fine">${t('Select a bar above to change the ranking. The single-cell columns are used for scoring the results only.','Wählen Sie oben einen Balken für die Rangfolge. Die Einzelzellspalten dienen nur der Bewertung.')}</p>
 <div class="line"><h3 id="which"></h3><label class="search"><input type="search" id="filterGene" aria-label="${t('Search shortlist','Liste durchsuchen')}" placeholder="${t('Find a gene or Ensembl ID','Gen oder Ensembl-ID suchen')}"></label>
 <label><input id="just" type="checkbox" style="display:inline;width:18px;vertical-align:middle;min-height:auto"> ${t('Islet hits only','Nur Inseltreffer')}</label></div>
 <div id="drawer"><div id="shortlist"></div></div>
 <div class="links"><a download href="genes.csv">${t('Download all 689 rows','Alle 689 Zeilen als CSV')} ↓</a><a href="methods.md" download>${t('Methods and reproducibility','Methoden und Reproduzierbarkeit')} ↓</a></div>
 <div class="story"><article><h3>${t('What the model saw','Welche Informationen die KI nutzt')}</h3><p>${t('I used the static gene vectors of Geneformer V2-104M and V2-316M. Each gene receives a score for similarity to eight islet examples minus similarity to eight acinar examples. The bulk neighbour method uses the same examples and 27 non-pancreas tissue profiles. All 16 examples are excluded from evaluation.','Ich nutzte die statischen Genvektoren von Geneformer V2-104M und V2-316M. Der Wert misst die mittlere Ähnlichkeit zu acht Inselgenen abzüglich der Ähnlichkeit zu acht Azinusgenen. Die Bulk-Methode nutzt die gleichen Beispiele und 27 andere Gewebe. Alle 16 Beispiele sind von der Wertung ausgeschlossen.')}</p></article>
 <article><h3>${t('What would I put in the report?','Was gehört in den Bericht?')}</h3><p>${t('The tissue ranking mostly picked out digestive cells. For the 25-gene list, the two-gland comparison recovered more genes that favoured islets over acinar and duct cells. That finding depends on the tissue panel and cutoffs. These profiles cannot distinguish alpha from beta cells or establish a change in a patient.','Die Geweberangliste erfasste vorwiegend Verdauungszellen. Bei 25 Genen identifizierte der Drüsenvergleich mehr Gene mit höherer Expression in Inselzellen als in Azinus- und Gangzellen. Das Ergebnis hängt von Geweben und Schwellen ab. Die Daten trennen weder Alpha- und Betazellen noch belegen sie Veränderungen bei Patienten.')}</p></article></div>
  <details><summary>${t('How do the six scores work?','Wie entstehen die sechs Werte?')}</summary>
 <p>${t('Bulk RNA-seq measures the whole tissue. To find the most organ-specific genes I divided expression in pancreas plus one by the highest expression in any other tissue plus one. The two bulk methods use the HPA and GTEx panels respectively. A third score divides GTEx pituitary expression plus one by salivary gland expression plus one. I explored that comparison after inspecting the first results.','Bulk-RNA-seq misst das gesamte Gewebe. Für die Gewebespezifität teile ich die Expression im Pankreas plus eins durch die höchste Expression in einem anderen Gewebe plus eins, jeweils für HPA und GTEx. Für den Drüsenvergleich teile ich den GTEx-Wert der Hypophyse plus eins durch den Wert der Speicheldrüse plus eins. Diesen Vergleich habe ich nach Sichtung der ersten Ergebnisse ergänzt.')}</p>
 <p>${t('Geneformer uses cosine similarity between pretrained vectors. Bulk neighbours uses correlation between log-transformed tissue profiles. Both subtract the average similarity to acinar genes from the average similarity to islet genes. Each score is ranked separately. Only the counts are comparable across methods.','Geneformer verwendet die Kosinusähnlichkeit vortrainierter Vektoren. Die Bulk-Methode nutzt die Korrelation logarithmierter Gewebeprofile. Beide ziehen von der mittleren Ähnlichkeit zu Inselgenen die mittlere Ähnlichkeit zu Azinusgenen ab. Nur die Trefferzahlen sind über die Methoden hinweg vergleichbar.')}</p>
 <p>${t('At 25 genes the gland ratio finds five hits with the older HPA v23 labels. In the GTEx pool and current reference it finds three. The two AI models find one and zero respectively with that same GTEx setting. For these small lists one gene makes a noticeable difference.','Bei 25 Genen liefert das Drüsenverhältnis fünf Treffer mit den älteren HPA-v23-Daten. Mit GTEx-Vorauswahl und aktueller Referenz sind es drei. Die KI-Modelle erreichen dabei einen bzw. keinen Treffer. Schon ein einzelnes Gen macht bei diesen kurzen Listen einen Unterschied.')}</p></details>
<details open><summary>${t('Data and interpretation','Daten und Interpretation')}</summary>
 <p>${t('I used downloadable Human Protein Atlas gene-level summaries of bulk RNA-seq (HPA and GTEx) and aggregated single-cell RNA-seq (GSE221237). Each shortlist starts with genes peaking in pancreas among the measured tissues, at least 1 nTPM in both pancreas panels, with a Geneformer token. Tissue ranking uses (pancreas + 1)/(highest other tissue + 1). The gland ratio is (GTEx pituitary + 1)/(GTEx salivary gland + 1).','Verwendet wurden zusammengefasste Daten des Human Protein Atlas aus Bulk-RNA-seq (HPA und GTEx) und Einzelzell-RNA-seq (GSE221237). Voraussetzung sind ein Expressionsmaximum im Pankreas im gewählten Panel, mindestens 1 nTPM im Pankreas in beiden Panels und ein Geneformer-Token. Die Geweberangfolge nutzt (Pankreas + 1)/(höchstes anderes Gewebe + 1). Der Drüsenvergleich nutzt (Hypophyse + 1)/(Speicheldrüse + 1) aus GTEx.')}</p>
 <p>${t('The reference combines cells by type across donors. The source study enriched endothelial cells. Gene counts describe the selected atlas profiles, with no patient-level inference. The v23 reference changes expression units and cell labels. These are exploratory sensitivity checks, not independent validation. Model pretraining may overlap public references.','Die Referenz fasst Zellen je Typ über Spender hinweg zusammen. Die Originalstudie reicherte Endothelzellen an. Die Ergebnisse beziehen sich auf Atlasprofile und erlauben keine Aussagen zu einzelnen Personen. In Version 23 ändern sich Einheiten und Zellgruppen. Die Vergleiche dienen der Sensitivitätsprüfung. Öffentliche Daten können sich mit den Trainingsdaten von Geneformer überschneiden.')}</p>
 <div class="links">${link('https://www.proteinatlas.org/humanproteome/tissue/data','HPA · GTEx')}${link('https://www.proteinatlas.org/humanproteome/single+cell/single+cell+type/data','HPA · scRNA-seq')}${link('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE221237','GSE221237')}${link('https://v23.proteinatlas.org/about/download','HPA v23')}${link('https://huggingface.co/ctheodoris/Geneformer','Geneformer V2')}</div></details>`
 byId('filterGene').value=state.search
 byId('just').checked=state.only
 byId('just').onchange=e=>{state.only=e.target.checked;table()}
 byId('filterGene').oninput=e=>{state.search=e.target.value;table()}
 for(const k of ['tissue','size','ref','cut'])byId(k).onchange=e=>{state[k]=+e.target.value;update()}
 byId('ranks').onclick=e=>{const b=e.target.closest('button');if(!b)return;state.method=+b.dataset.order;state.search='';byId('filterGene').value='';update();byId('ranks').children[state.method].focus({preventScroll:true})}
 update()
}
for(const code of ['de','en'])byId(code).onclick=()=>{german=code==='de';mount();const u=new URL(location.href);u.searchParams.set('lang',code);try{history.replaceState(null,'',u.href)}catch{}}
mount()
