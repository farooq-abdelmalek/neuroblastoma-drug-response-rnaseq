(() => {
  const genes = JSON.parse(document.getElementById('gene-data').textContent);
  const input = document.getElementById('gene');
  const result = document.getElementById('result');
  function add(parent, tag, value) {
    const node = document.createElement(tag);
    if (value !== undefined) node.textContent = value;
    parent.append(node);
    return node;
  }
  const signed = n => (n > 0 ? '+' : '') + n.toFixed(3);
  const adjusted = n => n === null ? 'Filtered' : n < .001 ? n.toExponential(2) : n.toPrecision(4);
  function show(query) {
    const key = query.trim().toUpperCase();
    result.replaceChildren();
    const matches = genes.filter(([symbol, id]) => symbol.toUpperCase() === key ||
      id === key || id.split('.')[0] === key);
    if (!matches.length) {
      add(result,'p','No exact match in the ranked coding genes. Try a gene symbol or Ensembl gene ID.');
      return;
    }
    if (matches.length > 1) add(result,'p','Multiple matches. Check the versioned Ensembl IDs.');
    for (const [symbol,id,early,late,change,influence] of matches) {
      add(result,'h3',symbol + '  ·  ' + id);
      const wrap = add(result,'div');
      wrap.className = 'table-wrap';
      const table = add(wrap,'table');
      table.setAttribute('aria-label',symbol+' estimates');
      const header = add(add(table,'thead'),'tr');
      for (const name of ['Comparison','Log₂ effect','95% interval','Adjusted P']) add(header,'th',name);
      const body = add(table,'tbody');
      for (const [name,e] of [['4 h',early],['24 h',late],['Interaction',change]]) {
        const tr = add(body,'tr');
        add(tr,'th',name).scope = 'row';
        if (!e) {
          add(tr,'td','Withheld · empty time point').colSpan = 3;
          continue;
        }
        const [v,lo,hi,q] = e;
        add(tr,'td',signed(v)).className = v > 0 ? 'up' : v < 0 ? 'down' : '';
        add(tr,'td',signed(lo)+' to '+signed(hi));
        add(tr,'td',adjusted(q));
      }
      if (change) {
        const q = change[3];
        const call = q === null ? 'Independent filtering excluded this gene from adjustment.'
          : q <= .05 ? 'The interaction met the 5% FDR threshold.'
          : 'The interaction did not meet the 5% FDR threshold.';
        add(result,'p',call);
      }
      if (influence) add(result,'p','Influence flag for '+influence+'. Interpret the magnitude cautiously.').className='flag';
    }
  }
  document.getElementById('search').addEventListener('submit',e => { e.preventDefault(); show(input.value); });
  document.querySelectorAll('.examples button').forEach(b => b.addEventListener('click',() => {
    input.value = b.textContent;
    show(input.value);
  }));
  show(input.value);
})();
