'use strict';
function createGuide($,element,jump,root){
  const model=$('model'), choices=$('choices'), caption=$('caption');
  let scene, state, identify;
  const lessons={
    pencil:['Six members of the pencil are singular', 'Complex parameters', 'from the paper',
      'Write a member as a s + b c and plot a/b. Here c is the triangle cubic. Select a marked parameter to see its singular set. The Segre cubic sits at infinity, where b vanishes.',
      'In characteristic zero the paper uses a Gröbner basis to finish the list. Only the two real points on either side of zero give a whole curve of singularities. The six points here are parameters, each representing one cubic.','lem:conference-pair'],
    signs:['Switching preserves every triangle sign', 'The signed pentagon', 'exact example',
      'Put ∞ at the centre. Start with positive sides and spokes, and negative diagonals. Choose a triple below, then switch a vertex to reverse every edge meeting it.',
      'Switching changes either two edges of a triangle or none. Its sign is the product of its three edge signs. Every coefficient of the triangle cubic therefore stays fixed.','lem:aligned-four-sets'],
    balance:['Reversing one edge unbalances eight pair sums', 'Fifteen pair sums', 'exact example',
      'Each pair lies in four triangles. Add their signs to get the entry m for that pair. The conference matrix gives two of each sign every time. Reverse a single edge and watch which sums change.',
      'An aligned four-set has the same sign on all four triangles. For six labels the sum of the fifteen squares equals sixteen times the number of aligned four-sets. The paper proves this by counting pairs of triangles with a common edge.','thm:frame-determinant'],
    volumes:['The two eigenspaces give the two chordal cubics', 'Squared volumes', 'local argument',
      'Over the reals project the six coordinate vectors onto the eigenspace of S with eigenvalue r. Each triple contributes its squared volume times the product of the corresponding three coordinates to the determinant.',
      'The squared volume is (5 + r σ)/100. Change the sign of r and the two weights trade places. On the hyperplane of coordinate sum zero, multiplying the determinant by 300 gives 5s + 3r c. The paper identifies its zero set with a chordal cubic.','thm:pencil']
  };
  const labels=['0','1','2','3','4','∞'], ids=labels.map((_,i)=>i);
  const extend=t=>ids.filter(i=>i>t[t.length-1]).map(i=>[...t,i]);
  const pairs=ids.flatMap(i=>extend([i])), triples=pairs.flatMap(extend), fours=triples.flatMap(extend);
  const name=t=>t.map(i=>labels[i]).join('');
  function edge(i,j){
    const d=Math.abs(i-j);
    return (i===5||j===5||d===1||d===4?1:-1) *
      (state.switches>>i&1?-1:1)*(state.switches>>j&1?-1:1) *
      (state.flip>=0&&pairs[state.flip].includes(i)&&pairs[state.flip].includes(j)?-1:1);
  }
  const sign=([a,b,c])=>edge(a,b)*edge(b,c)*edge(c,a);
  const pm=x=>x>0?'+':'−';
  function symbol(label,form,scope='sec:introduction'){
    const el=element('span',label);identify?.(el,form,scope);return el;
  }
  function button(box,label,act,pressed){
    const b=element('button',label);
    if(pressed!==undefined)b.setAttribute('aria-pressed',pressed);
    b.onclick=()=>{
      const keyboard=b.matches(':focus-visible');
      const buttons=()=>[...$('reader').querySelectorAll('#model button,#choices button')];
      const at=buttons().indexOf(b);act();draw();
      if(keyboard)buttons()[at]?.focus({preventScroll:true});
    };
    box.append(b);return b;
  }
  function row(cls='c-result'){
    const el=element('div','',cls);model.append(el);return el;
  }
  function canvas(title,width,height){
    const svg=document.createElementNS('http://www.w3.org/2000/svg','svg');
    svg.setAttribute('viewBox','0 0 '+width+' '+height);
    svg.setAttribute('role','img');svg.setAttribute('aria-label',title);
    model.append(svg);
    return (tag,props,label='')=>{
      const el=document.createElementNS(svg.namespaceURI,tag);
      Object.entries(props).forEach(([k,v])=>el.setAttribute(k,v));
      el.textContent=label;svg.append(el);
    };
  }
  function signs(){
    const t=triples[state.triple],points=ids.map(i=>i===5?[150,133]:
      [150+107*Math.sin(2*i*Math.PI/5),133-107*Math.cos(2*i*Math.PI/5)]);
    const mark=canvas('Solid positive and dashed negative edges. Triangle '+name(t)+' is highlighted.',300,250);
    for(const on of [false,true])for(const [i,j] of pairs){
      if((t.includes(i)&&t.includes(j))!==on)continue;
      const [x1,y1]=points[i],[x2,y2]=points[j],s=edge(i,j);
      mark('line',{x1,y1,x2,y2,stroke:s>0?'var(--blue)':'var(--rust)',
        'stroke-dasharray':s>0?'none':'6 4','stroke-width':on?3.4:1.6,opacity:on?1:.38});
    }
    points.forEach(([x,y],i)=>{
      mark('circle',{cx:x,cy:y,r:14,fill:'var(--paper)',stroke:t.includes(i)?'var(--ink)':'var(--muted)'});
      mark('text',{x,y:y+6},labels[i]);
    });
    const [a,b,c]=t;
    row().append(symbol('σ','\\sigma_S'),'('+name(t)+') = '+[edge(a,b),edge(b,c),edge(c,a)].map(x=>'('+pm(x)+')').join(' ')+' = '+pm(sign(t))+'1');
    const toggles=row('c-switch');toggles.setAttribute('role','group');toggles.setAttribute('aria-label','Switch a vertex');
    labels.forEach((label,i)=>button(toggles,label,()=>state.switches^=1<<i,!!(state.switches>>i&1)));
    button(choices,'Previous triple',()=>state.triple=(state.triple+19)%20);
    button(choices,'Next triple',()=>state.triple=(state.triple+1)%20);
    caption.textContent='Choose a vertex to switch it. Solid edges are positive. Dashed edges are negative. The highlighted triangle contributes '+pm(sign(t))+'1 as its coefficient.';
  }
  function balance(){
    const grid=row('c-grid');
    let total=0;
    pairs.forEach(([i,j],k)=>{
      const values=ids.filter(a=>a!==i&&a!==j).map(a=>sign([i,j,a]));
      const m=values.reduce((a,b)=>a+b);
      total+=m*m;
      const b=button(grid,name([i,j]),()=>state.flip=state.flip===k?-1:k,state.flip===k);
      b.append(element('small',values.map(pm).join('')),element('span',String(m)));
      if(m)b.classList.add('c-nonzero');
    });
    const aligned=fours.filter(t=>new Set(t.map(i=>sign(t.filter(j=>j!==i)))).size===1);
    row().append('∑ ',symbol('m','m(\\alpha\\beta)','sec:two-graphs'),'² = '+total+' = 16 × '+aligned.length);
    button(choices,'Flip next edge',()=>state.flip=(state.flip+1)%pairs.length);
    caption.textContent='Choose a pair to reverse only that edge. '+(aligned.length?'Aligned four-sets are '+aligned.map(name).join(' and ')+'.':'No four-set is aligned.');
  }
  function volumes(){
    const r=state.root*Math.sqrt(5);
    row().append(symbol('r','r'),' = '+pm(r)+'√5');
    for(const s of [1,-1]){
      const weight=(5+r*s)/100;
      const group=row('c-volumes');
      group.append(element('div','σ = '+pm(s)+'1     ·     (5 '+pm(s*r)+' √5) / 100'));
      for(const t of triples.filter(t=>sign(t)===s)){
        const cell=element('div',name(t));
        const bar=element('span','');
        bar.style.height=(weight*1000)+'%';
        cell.append(bar);group.append(cell);
      }
    }
    row().append('300 det ',symbol('Xᵣ','X_r'),' = 5',symbol('s','s','paper-start'),' '+pm(r)+' 3√5 ',symbol('c','c_S'));
    button(choices,'Exchange eigenspaces',()=>state.root*=-1);
    caption.textContent='Bars use the same scale from 0 to 0.10. Ten copies of each weight sum to 1. The determinant identity below the bars assumes the coordinates sum to zero.';
  }
  model.addEventListener('click',event=>{
    const member=event.target.dataset.member;
    if(member!==undefined){state.member=Number(member);draw()}
  });
  function pencil(){
    const p=Math.sqrt(5)/3,q=Math.sqrt(3);
    const members=[
      [-p,0,'−√5/3','5s − 3√5 c','A rational normal quartic',22],
      [p,0,'√5/3','5s + 3√5 c','A rational normal quartic',22],
      [0,0,'0','c','Six ordinary nodes',6],
      [0,q,'i√3','c + i√3 s','Five A₂ singularities',10],
      [0,-q,'−i√3','c − i√3 s','Five A₂ singularities',10],
      [null,null,'∞','s','Ten ordinary nodes',10]];
    const mark=canvas('Finite parameters in the complex plane and the separate point at infinity.',320,238);
    mark('path',{d:'M12 119H308 M160 12V226',fill:'none',stroke:'var(--muted)'});
    mark('text',{x:287,y:107},'Re');mark('text',{x:133,y:19},'Im');
    members.forEach(([re,im,label],i)=>{
      const x=re===null?277:160+52*re,y=im===null?29:119-52*im;
      const active=i===state.member;
      mark('circle',{'data-member':i,cx:x,cy:y,r:active?8:4,fill:active?'var(--rust)':'var(--blue)'});
      mark('circle',{'data-member':i,cx:x,cy:y,r:16,fill:'transparent',opacity:0});
      mark('text',{'data-member':i,x:x+(im?36:re===null?21:re?Math.sign(re)*18:0),y:y+(im||re===null?5:26)},label);
    });
    const [,,label,form,sing,mult]=members[state.member];
    const line=row();
    for(const token of form.split(/([sc])/))line.append(token==='s'?symbol('s','s','paper-start'):token==='c'?symbol('c','c_S'):token);
    line.append('   ·   '+sing);
    members.forEach((entry,i)=>button(choices,entry[2],()=>state.member=i,i===state.member));
    caption.textContent='At '+label+' the resultant vanishes to order '+mult+'. Its six orders sum to 80. The point at infinity is shown separately.';
  }
  function draw(){
    model.replaceChildren();choices.replaceChildren();
    ({pencil,signs,balance,volumes})[scene]();
    button(choices,'Reset',()=>state=initial());
  }
  const initial=()=>({member:1,triple:3,root:1,flip:-1,switches:0});
  function show(key,claim,node){
    const step=profile.visuals[key];
    scene=step?.scene;
    if(!step)return;
    if(!scene)return showPlate($,element,step,node);
    const plate=step.plate;
    state=initial();
    const [title,heading,kind,intro,lesson,next]=lessons[scene];
    $('number').textContent=node.number;
    $('page').href=pdf(node.page);$('page').textContent='Paper · p. '+node.page+' ↗';
    $('guideTitle').textContent=title;$('figtitle').textContent=heading;$('kind').textContent=kind;
    $('seeLean').hidden=true;
    $('plate').hidden=!plate;
    if(plate){
      $('plate').href=doc+'visual_proof/guide.pdf#page='+(plate+1);
      $('plate').textContent='Visual guide · plate '+plate;
    }
    for(const a of root.querySelectorAll('.chapters a:not(#indexLink)')){
      if(profile.visuals[a.hash.slice(1)]?.scene===scene)a.setAttribute('aria-current','page');
      else a.removeAttribute('aria-current');
    }
    $('text').replaceChildren(element('h3',title),element('p',intro),element('p',lesson),
      jump(next,lessons[profile.visuals[next].scene][0]+' →'));
    draw();
  }
  return {show,identify(fn){identify=fn},save:()=>({scene,state:{...state}}),restore(s){if(scene&&s?.scene===scene){state={...s.state};draw()}}};
}
