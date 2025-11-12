/* app.js — fixes:
   - onSizeChange implemented and wired
   - removed lock button
   - scrolling for large matrices
   - small table rendering for operation matrices
   - RREF displayed
   - robust eigen fallback
*/

'use strict';

/* -----------------------
   Complex helper
   ----------------------- */
class Complex {
  constructor(re = 0, im = 0) { this.re = Number(re)||0; this.im = Number(im)||0; }
  static from(x){ if(x instanceof Complex) return x; if(typeof x === 'number') return new Complex(x,0); if(typeof x === 'string') return parseComplex(x); if(x && 're' in x && 'im' in x) return new Complex(x.re,x.im); if(x && 'x' in x && 'y' in x) return new Complex(x.x,x.y); return new Complex(0,0); }
  add(b){ b=Complex.from(b); return new Complex(this.re+b.re, this.im+b.im); }
  sub(b){ b=Complex.from(b); return new Complex(this.re-b.re, this.im-b.im); }
  mul(b){ b=Complex.from(b); return new Complex(this.re*b.re - this.im*b.im, this.re*b.im + this.im*b.re); }
  div(b){ b=Complex.from(b); const denom = b.re*b.re + b.im*b.im; return new Complex((this.re*b.re + this.im*b.im)/denom, (this.im*b.re - this.re*b.im)/denom); }
  neg(){ return new Complex(-this.re, -this.im); }
  conj(){ return new Complex(this.re, -this.im); }
  abs(){ return Math.hypot(this.re, this.im); }
  eq(b, tol=1e-9){ b=Complex.from(b); return Math.abs(this.re-b.re)<=tol && Math.abs(this.im-b.im)<=tol; }
  isReal(tol=1e-9){ return Math.abs(this.im) <= tol; }

  _clean(x, digits=6){ if(!isFinite(x)) return x; if(Math.abs(x - Math.round(x)) < 1e-9) return Math.round(x); const p = Math.pow(10, digits); return Math.round(x*p)/p; }

  toString(fracMode=false){
    if(fracMode){
      const r = rationalApproxStr(this.re);
      const i = rationalApproxStr(this.im);
      if(Math.abs(this.im) < 1e-12) return r;
      if(Math.abs(this.re) < 1e-12) { if(i==='1') return 'i'; if(i==='-1') return '-i'; return i + 'i'; }
      const sign = this.im >= 0 ? '+' : '-';
      const imabs = Math.abs(this.im);
      const imstr = rationalApproxStr(imabs);
      const imfinal = (imstr === '1' ? 'i' : imstr + 'i');
      return `${r}${sign}${imfinal}`;
    } else {
      const re = this._clean(this.re, 6);
      const im = this._clean(this.im, 6);
      if(Math.abs(im) < 1e-12) return `${re}`;
      if(Math.abs(re) < 1e-12){ if(Math.abs(im-1)<1e-12) return 'i'; if(Math.abs(im+1)<1e-12) return '-i'; return `${im}i`; }
      const sign = im >= 0 ? '+' : '-';
      return `${re}${sign}${Math.abs(im)}i`;
    }
  }
}

/* -----------------------
   Parsing helpers
   ----------------------- */
function parseComplex(s){
  if(s == null) return new Complex(0,0);
  s = String(s).trim();
  if(s === '') return new Complex(0,0);
  s = s.replace(/\u2212/g,'-').replace(/\s+/g,'');
  const iPos = s.indexOf('i');
  if(iPos === -1){
    return new Complex(parseRational(s), 0);
  } else {
    let splitIndex = -1;
    for(let k=s.length-1;k>=0;k--){
      const ch = s[k];
      if((ch==='+'||ch==='-') && k!==0 && k < iPos){ splitIndex = k; break; }
    }
    if(splitIndex === -1){
      let imagPart = s.replace('i','');
      if(imagPart === '' || imagPart === '+') imagPart = '1';
      if(imagPart === '-') imagPart = '-1';
      return new Complex(0, parseRational(imagPart));
    } else {
      const realPart = s.slice(0, splitIndex);
      let imagPart = s.slice(splitIndex).replace('i','');
      if(imagPart === '' || imagPart === '+') imagPart = '1';
      if(imagPart === '-') imagPart = '-1';
      return new Complex(parseRational(realPart), parseRational(imagPart));
    }
  }
}
function parseRational(token){
  token = String(token).trim();
  if(token === '') return 0;
  if(token.includes('/')){
    const parts = token.split('/');
    if(parts.length === 2){
      const a = Number(parts[0]), b = Number(parts[1]);
      if(!Number.isFinite(a)||!Number.isFinite(b) || b===0) return NaN;
      return a/b;
    }
  }
  const v = Number(token);
  return Number.isFinite(v) ? v : NaN;
}
function rationalApproxStr(x, maxDen=10000, tol=1e-10){
  if(!isFinite(x)) return String(x);
  if(Math.abs(x - Math.round(x)) < 1e-12) return String(Math.round(x));
  let sign = x < 0 ? -1 : 1; x = Math.abs(x);
  let h1=1,h2=0,k1=0,k2=1,b=x;
  for(let iter=0; iter<32; iter++){
    const ai = Math.floor(b);
    const h = ai*h1 + h2;
    const k = ai*k1 + k2;
    if(k>maxDen) break;
    if(Math.abs(h/k - x) < tol) return (sign===-1?'-':'') + h + (k===1? '': '/' + k);
    h2=h1; h1=h; k2=k1; k1=k;
    b = 1/(b - ai);
    if(!isFinite(b)) break;
  }
  for(let d=1; d<=1000; d++){
    const n = Math.round(x*d);
    if(Math.abs(x - n/d) < tol) return (sign===-1?'-':'') + n + (d===1?'':'/'+d);
  }
  return String(Number((sign*x).toPrecision(6)));
}

/* -----------------------
   Matrix & linear algebra (Complex)
   ----------------------- */
function zerosComplex(r,c){ const M = new Array(r); for(let i=0;i<r;i++){ M[i]=new Array(c); for(let j=0;j<c;j++) M[i][j]=new Complex(0,0);} return M; }
function cloneComplexMatrix(A){ return A.map(row => row.map(v => new Complex(v.re, v.im))); }
function swapRows(A,i,j){ const tmp=A[i]; A[i]=A[j]; A[j]=tmp; }

/* RREF-like elimination */
function gaussianElimination(Aorig){
  const A = cloneComplexMatrix(Aorig);
  const n = A.length, m = A[0].length;
  let rank = 0;
  const EPS = 1e-12;
  let row = 0;
  for(let col=0; col<m && row<n; col++){
    let sel=-1, maxAbs=0;
    for(let i=row;i<n;i++){ const v=A[i][col].abs(); if(v>maxAbs+EPS){ maxAbs=v; sel=i; } }
    if(sel===-1 || maxAbs < EPS) continue;
    swapRows(A, row, sel);
    const pivot = A[row][col];
    for(let j=col;j<m;j++) A[row][j] = A[row][j].div(pivot);
    for(let i=0;i<n;i++){
      if(i===row) continue;
      const factor = A[i][col];
      if(factor.abs() < EPS) continue;
      for(let j=col;j<m;j++) A[i][j] = A[i][j].sub(factor.mul(A[row][j]));
    }
    row++; rank++;
  }
  return { rref: A, rank };
}

function determinant(Aorig){
  const n = Aorig.length; if(n !== Aorig[0].length) return null;
  const A = cloneComplexMatrix(Aorig);
  let det = new Complex(1,0); const EPS = 1e-12;
  for(let i=0;i<n;i++){
    let pivot=i, maxAbs=A[i][i].abs();
    for(let r=i+1;r<n;r++){ const v=A[r][i].abs(); if(v>maxAbs){ maxAbs=v; pivot=r; } }
    if(maxAbs < EPS) return new Complex(0,0);
    if(pivot !== i){ swapRows(A,pivot,i); det = det.neg(); }
    const diag = A[i][i]; det = det.mul(diag);
    for(let r=i+1;r<n;r++){
      const factor = A[r][i].div(diag);
      for(let c=i;c<n;c++) A[r][c] = A[r][c].sub(factor.mul(A[i][c]));
    }
  }
  return det;
}

function inverseMatrix(Aorig){
  const n = Aorig.length; if(n !== Aorig[0].length) return null;
  const A = cloneComplexMatrix(Aorig); const I = zerosComplex(n,n);
  for(let i=0;i<n;i++) I[i][i] = new Complex(1,0);
  const EPS = 1e-12;
  for(let i=0;i<n;i++){
    let pivot=i, maxAbs=A[i][i].abs();
    for(let r=i+1;r<n;r++){ const v=A[r][i].abs(); if(v>maxAbs){ maxAbs=v; pivot=r; } }
    if(maxAbs < EPS) return null;
    if(pivot !== i){ swapRows(A,pivot,i); swapRows(I,pivot,i); }
    const diag = A[i][i];
    for(let c=0;c<n;c++){ A[i][c] = A[i][c].div(diag); I[i][c] = I[i][c].div(diag); }
    for(let r=0;r<n;r++){
      if(r===i) continue; const factor = A[r][i];
      for(let c=0;c<n;c++){ A[r][c] = A[r][c].sub(factor.mul(A[i][c])); I[r][c] = I[r][c].sub(factor.mul(I[i][c])); }
    }
  }
  return I;
}

function conjugateTranspose(A){ const r=A.length,c=A[0].length; const B=zerosComplex(c,r); for(let i=0;i<r;i++) for(let j=0;j<c;j++) B[j][i]=A[i][j].conj(); return B; }
function cofactorMatrix(Aorig){ const n=Aorig.length; if(n !== Aorig[0].length) return null; const cof=zerosComplex(n,n);
  for(let i=0;i<n;i++) for(let j=0;j<n;j++){
    const minor=[]; for(let r=0;r<n;r++){ if(r===i) continue; const row=[]; for(let c=0;c<n;c++){ if(c===j) continue; row.push(Aorig[r][c]); } minor.push(row); }
    const detMinor = determinant(minor);
    cof[i][j] = detMinor ? detMinor.mul(new Complex(((i+j)%2===0)?1:-1,0)) : new Complex(0,0);
  }
  return cof;
}
function adjugate(A){ const cof = cofactorMatrix(A); if(!cof) return null; const n = cof.length; const adj = zerosComplex(n,n); for(let i=0;i<n;i++) for(let j=0;j<n;j++) adj[i][j] = cof[j][i]; return adj; }

function nullspace(Aorig){
  const Rinfo = gaussianElimination(Aorig);
  const R = Rinfo.rref;
  const n = R.length, m = R[0].length, EPS = 1e-9;
  const pivotPos=[];
  for(let i=0;i<n;i++){ let pos=-1; for(let j=0;j<m;j++){ if(Math.abs(R[i][j].re)>EPS || Math.abs(R[i][j].im)>EPS){ pos=j; break; } } if(pos!==-1) pivotPos.push(pos); }
  const pivSet = new Set(pivotPos);
  const freeCols = []; for(let j=0;j<m;j++) if(!pivSet.has(j)) freeCols.push(j);
  const basis=[];
  for(const free of freeCols){
    const vec = new Array(m).fill(null).map(_=>new Complex(0,0));
    vec[free] = new Complex(1,0);
    for(let i=0;i<pivotPos.length;i++){
      const pj = pivotPos[i];
      const coeff = R[i][free];
      vec[pj] = (new Complex(0,0)).sub(coeff);
    }
    basis.push(vec);
  }
  return basis;
}
function columnSpaceBasis(Aorig){
  const R = gaussianElimination(Aorig).rref;
  const n = R.length, m = R[0].length;
  const pivotCols = [];
  for(let i=0;i<n;i++){ for(let j=0;j<m;j++){ if(Math.abs(R[i][j].re)>1e-9 || Math.abs(R[i][j].im)>1e-9){ pivotCols.push(j); break; } } }
  const basis = [];
  for(const c of pivotCols){ const col=[]; for(let r=0;r<n;r++) col.push(Aorig[r][c]); basis.push(col); }
  return basis;
}
function rowSpaceBasis(Aorig){
  const R = gaussianElimination(Aorig).rref;
  const basis = [];
  for(let i=0;i<R.length;i++){
    let nz=false;
    for(let j=0;j<R[0].length;j++) if(Math.abs(R[i][j].re)>1e-9 || Math.abs(R[i][j].im)>1e-9) { nz=true; break; }
    if(nz) basis.push(R[i].map(v=>new Complex(v.re,v.im)));
  }
  return basis;
}
function leftNullspace(Aorig){ const At = transposeMatrix(Aorig); return nullspace(At); }
function transposeMatrix(A){ const r=A.length,c=A[0].length; const T=zerosComplex(c,r); for(let i=0;i<r;i++) for(let j=0;j<c;j++) T[j][i]=new Complex(A[i][j].re, A[i][j].im); return T; }

/* numeric helpers */
function toNumericReal(A){ return A.map(row => row.map(v => v.re)); }
function toNumericComplexObj(A){ return A.map(row => row.map(v => ({x:v.re, y:v.im}))); }

/* render small matrix as table with brackets */
function renderSmallMatrixHTML(A, fracMode){
  if(!A) return '<div class="small-matrix">—</div>';
  const rows = A.map(row => '<tr>' + row.map(v => `<td>${Complex.from(v).toString(fracMode)}</td>`).join('') + '</tr>').join('');
  return `<div class="small-matrix"><div class="m-bracket">[</div><table>${rows}</table><div class="m-bracket">]</div></div>`;
}

/* -----------------------
   App state & UI wiring
   ----------------------- */
const state = { rows:2, cols:2, cells:[], debounceTimer:null, displayFraction:true };
const elements = {};

function init(){
  elements.rowsInput = document.getElementById('rowsInput');
  elements.colsInput = document.getElementById('colsInput');
  elements.resetBtn = document.getElementById('resetBtn');
  elements.matrixWrap = document.getElementById('matrixWrap');
  elements.displayModeToggle = document.getElementById('displayModeToggle');
  elements.toggleLabel = document.querySelector('.toggle-label');

  elements.rref = document.getElementById('rref');
  elements.dimension = document.getElementById('dimension');
  elements.rank = document.getElementById('rank');
  elements.rowcol = document.getElementById('rowcol');

  elements.rowSpace = document.getElementById('rowSpace');
  elements.colSpace = document.getElementById('colSpace');
  elements.nullSpace = document.getElementById('nullSpace');
  elements.leftNullSpace = document.getElementById('leftNullSpace');

  elements.transpose = document.getElementById('transpose');
  elements.determinant = document.getElementById('determinant');
  elements.inverse = document.getElementById('inverse');
  elements.adjoint = document.getElementById('adjoint');
  elements.cofactor = document.getElementById('cofactor');

  elements.eigenvalues = document.getElementById('eigenvalues');
  elements.eigenvectors = document.getElementById('eigenvectors');

  state.rows = Number(elements.rowsInput.value) || 2;
  state.cols = Number(elements.colsInput.value) || 2;
  state.displayFraction = elements.displayModeToggle.checked;
  elements.toggleLabel.textContent = 'Display: ' + (state.displayFraction ? 'Fraction' : 'Decimal');

  state.cells = [['1','2'], ['3','4']];

  renderMatrix();

  elements.rowsInput.addEventListener('change', onSizeChange);
  elements.colsInput.addEventListener('change', onSizeChange);
  elements.resetBtn.addEventListener('click', () => { state.rows=2; state.cols=2; elements.rowsInput.value=2; elements.colsInput.value=2; state.cells=[['1','2'],['3','4']]; renderMatrix(); scheduleCompute(); });

  elements.displayModeToggle.addEventListener('change', (e)=>{ state.displayFraction = e.target.checked; elements.toggleLabel.textContent = 'Display: ' + (state.displayFraction ? 'Fraction' : 'Decimal'); scheduleCompute(); });

  scheduleCompute();
}

/* Size change handler (wired correctly) */
function onSizeChange(){
  const newR = Math.max(1, Number(elements.rowsInput.value) || 1);
  const newC = Math.max(1, Number(elements.colsInput.value) || 1);
  const old = state.cells;
  const newCells = [];
  for(let i=0;i<newR;i++){
    const row = [];
    for(let j=0;j<newC;j++){
      row.push((old[i] && old[i][j] !== undefined) ? old[i][j] : '');
    }
    newCells.push(row);
  }
  state.rows = newR; state.cols = newC; state.cells = newCells;
  renderMatrix();
  scheduleCompute();
}

/* render matrix grid, with dynamic brackets font-size */
function renderMatrix(){
  const r = state.rows, c = state.cols;
  while(state.cells.length < r) state.cells.push(new Array(c).fill(''));
  while(state.cells.length > r) state.cells.pop();
  for(let i=0;i<r;i++){ while(state.cells[i].length < c) state.cells[i].push(''); while(state.cells[i].length > c) state.cells[i].pop(); }

  elements.matrixWrap.innerHTML = '';
  const grid = document.createElement('div');
  grid.className = 'matrix-grid';
  grid.style.gridTemplateColumns = `repeat(${c}, minmax(80px, 1fr))`;

  for(let i=0;i<r;i++){
    for(let j=0;j<c;j++){
      const input = document.createElement('input');
      input.className = 'cell-input';
      input.type = 'text';
      input.value = state.cells[i][j] ?? '';
      input.dataset.r = i; input.dataset.c = j;
      input.placeholder = '0';
      input.addEventListener('input', onCellInput);
      input.addEventListener('keydown', onCellKeyDown);
      input.addEventListener('blur', onCellBlur);
      input.addEventListener('focus', onCellFocus);
      grid.appendChild(input);
    }
  }
  elements.matrixWrap.appendChild(grid);

  const left = document.getElementById('bracketLeft'), right = document.getElementById('bracketRight');
  const fontSize = Math.max(34, Math.min(120, r * 18));
  left.style.fontSize = fontSize + 'px';
  right.style.fontSize = fontSize + 'px';
}

/* read matrix values as Complex */
function readMatrixParsed(){
  const r = state.rows, c = state.cols; const M = zerosComplex(r,c);
  for(let i=0;i<r;i++) for(let j=0;j<c;j++){ const raw = state.cells[i][j] ?? ''; M[i][j] = parseComplex(raw); }
  return M;
}

/* cell events */
function onCellInput(e){ const input=e.target; const i=Number(input.dataset.r), j=Number(input.dataset.c); state.cells[i][j] = input.value; scheduleCompute(); }
function onCellBlur(e){ const i=Number(e.target.dataset.r), j=Number(e.target.dataset.c); state.cells[i][j] = (state.cells[i][j]||'').trim(); cleanupEmptyRowsCols(); scheduleCompute(); }
function onCellFocus(e){ e.target.select(); }

/* keyboard behaviors (including up/down arrow) */
function onCellKeyDown(e){
  const input = e.target; const r = Number(input.dataset.r), c = Number(input.dataset.c);
  const caretPos = input.selectionStart; const val = input.value;
  if(e.key === 'Tab'){ e.preventDefault(); if(c === state.cols - 1){ state.cols += 1; elements.colsInput.value = state.cols; for(let i=0;i<state.rows;i++) state.cells[i].push(''); renderMatrix(); focusCell(r, state.cols-1); } else focusCell(r, c+1); return; }
  if(e.key === ' '){ e.preventDefault(); if(c === state.cols - 1){ if(r === state.rows - 1){ state.rows += 1; elements.rowsInput.value = state.rows; state.cells.push(new Array(state.cols).fill('')); renderMatrix(); focusCell(state.rows-1, 0); } else focusCell(r+1,0); } else focusCell(r,c+1); return; }
  if(e.key === 'ArrowLeft'){ if(caretPos === 0){ e.preventDefault(); if(c===0){ if(r>0) focusCell(r-1, state.cols-1, true); } else focusCell(r,c-1, true); } }
  if(e.key === 'ArrowRight'){ if(caretPos === val.length){ e.preventDefault(); if(c===state.cols-1){ if(r < state.rows - 1) focusCell(r+1,0); } else focusCell(r,c+1); } }
  if(e.key === 'ArrowUp'){ e.preventDefault(); if(r > 0) focusCell(r-1, c, true, caretPos); }
  if(e.key === 'ArrowDown'){ e.preventDefault(); if(r < state.rows - 1) focusCell(r+1, c, true, caretPos); }
  if(e.key === 'Backspace' || e.key === 'Delete'){ if(val === ''){ e.preventDefault(); if(c === 0){ if(r>0) focusCell(r-1, state.cols-1, true); } else focusCell(r, c-1, true); } }
}

/* focus helper */
function focusCell(r,c, putCaretAtEnd=false, caretPos=0){ renderMatrix(); const inputs = elements.matrixWrap.querySelectorAll('.cell-input'); for(const el of inputs){ if(Number(el.dataset.r)===r && Number(el.dataset.c)===c){ el.focus(); const v = el.value||''; if(putCaretAtEnd){ const pos = Math.min(v.length, caretPos || v.length); el.setSelectionRange(pos,pos); } else el.setSelectionRange(0,0); break; } } }

/* remove empty rows/columns when unlocked (there's no lock now) */
function cleanupEmptyRowsCols(){
  let changed=false;
  for(let i = state.cells.length - 1; i >= 0; i--){
    const empty = state.cells[i].every(cell => (cell === null || cell === undefined || String(cell).trim() === ''));
    if(empty && state.cells.length > 1){ state.cells.splice(i,1); state.rows -= 1; changed=true; }
  }
  if(state.cols > 1){
    for(let j = state.cols - 1; j >= 0; j--){
      let empty = true;
      for(let i=0;i<state.rows;i++){
        const v = state.cells[i][j];
        if(!(v === null || v === undefined || String(v).trim() === '')) { empty=false; break; }
      }
      if(empty && state.cols > 1){ for(let i=0;i<state.rows;i++) state.cells[i].splice(j,1); state.cols -= 1; changed=true; }
    }
  }
  if(changed){ elements.rowsInput.value = state.rows; elements.colsInput.value = state.cols; renderMatrix(); }
}

/* debounce compute */
function scheduleCompute(){ if(state.debounceTimer) clearTimeout(state.debounceTimer); state.debounceTimer = setTimeout(()=> computeAll(), 180); }

/* animate block (small visual) */
function animateBlock(id){ const el = document.getElementById(id); if(!el) return; el.classList.add('updating'); setTimeout(()=>el.classList.remove('updating'), 320); }

/* compute & render all outputs including RREF */
function computeAll(){
  const M = readMatrixParsed(); const r = state.rows, c = state.cols;

  // RREF
  const rrefRes = gaussianElimination(M);
  elements.rref.innerHTML = renderSmallMatrixHTML(rrefRes.rref, state.displayFraction);
  animateBlock('rrefPanel');

  // info
  elements.dimension.textContent = `Dimension: ${r} × ${c}`;
  const rank = rrefRes.rank;
  elements.rank.textContent = `Rank: ${rank}`;
  elements.rowcol.textContent = `Rows: ${r}, Columns: ${c}`;
  animateBlock('infoPanel');

  // spaces
  const rowBasis = rowSpaceBasis(M);
  elements.rowSpace.innerHTML = `Row space basis (${rowBasis.length}):\n` + (rowBasis.length ? rowBasis.map(v => renderSmallMatrixHTML([v], state.displayFraction)).join('<br/>') : '0');

  const colBasis = columnSpaceBasis(M);
  elements.colSpace.innerHTML = `Column space basis (${colBasis.length}):\n` + (colBasis.length ? colBasis.map(col => renderSmallMatrixHTML(col.map(x=>[x]), state.displayFraction)).join('<br/>') : '0');

  const nullBasis = nullspace(M);
  elements.nullSpace.innerHTML = `Null space basis (${nullBasis.length}):\n` + (nullBasis.length ? nullBasis.map(v => renderSmallMatrixHTML([v], state.displayFraction)).join('<br/>') : '0');

  const leftNull = leftNullspace(M);
  elements.leftNullSpace.innerHTML = `Left nullspace basis (${leftNull.length}):\n` + (leftNull.length ? leftNull.map(v => renderSmallMatrixHTML([v], state.displayFraction)).join('<br/>') : '0');

  // transpose
  const T = transposeMatrix(M);
  elements.transpose.innerHTML = `Transpose (${c}×${r}):\n` + renderSmallMatrixHTML(T, state.displayFraction);

  // determinant
  let detText = 'N/A';
  if(r===c){ const det = determinant(M); detText = det ? det.toString(state.displayFraction) : '0'; }
  elements.determinant.textContent = `Determinant: ${detText}`;

  // inverse
  if(r===c){
    const inv = inverseMatrix(M);
    elements.inverse.innerHTML = inv ? `Inverse:\n${renderSmallMatrixHTML(inv, state.displayFraction)}` : 'Inverse: N/A (singular)';
  } else elements.inverse.textContent = 'Inverse: N/A (non-square)';

  // adjoint
  const adj = conjugateTranspose(M);
  elements.adjoint.innerHTML = `Adjoint (A†):\n${renderSmallMatrixHTML(adj, state.displayFraction)}`;

  // cofactor
  const cof = (r===c) ? cofactorMatrix(M) : null;
  elements.cofactor.innerHTML = cof ? `Cofactor matrix:\n${renderSmallMatrixHTML(cof, state.displayFraction)}` : 'Cofactor matrix: N/A';

  // eigen
  if(r === c){
    try {
      const eigRes = computeEigen(M);
      const lambdas = eigRes.values || [];
      const eigVecs = eigRes.vectors || [];
      elements.eigenvalues.innerHTML = 'Eigenvalues:\n' + (lambdas.length ? lambdas.map(l => l.toString(state.displayFraction)).join('<br/>') : 'N/A');
      elements.eigenvectors.innerHTML = 'Eigenvectors (columns):\n' + (eigVecs.length ? eigVecs.map(v => renderSmallMatrixHTML([v], state.displayFraction)).join('<br/>') : 'N/A');
    } catch(err){
      elements.eigenvalues.textContent = 'Eigenvalues: computation failed';
      elements.eigenvectors.textContent = 'Eigenvectors: computation failed';
      console.warn('eig error fallback', err);
    }
  } else {
    elements.eigenvalues.textContent = 'Eigenvalues: N/A (non-square)';
    elements.eigenvectors.textContent = 'Eigenvectors: N/A (non-square)';
  }

  animateBlock('matrixOps'); animateBlock('eigsPanel');

  // checks
  runChecks(M);
}

/* robust eigen computation (as in previous update) */
function computeEigen(A){
  const n = A.length;
  const anyComplex = A.some(row => row.some(v => !v.isReal()));
  if(!anyComplex){
    const Areal = toNumericReal(A);
    const eig = numeric.eig(Areal);
    const values = [];
    if(eig && eig.lambda && eig.lambda.x){
      for(let i=0;i<eig.lambda.x.length;i++) values.push(new Complex(eig.lambda.x[i], eig.lambda.y ? eig.lambda.y[i] : 0));
    }
    const vectors = [];
    if(eig && eig.E){
      const E = eig.E;
      if(E.x && E.y){
        for(let col=0; col<E.x[0].length; col++){
          const v=[];
          for(let row=0; row<E.x.length; row++) v.push(new Complex(E.x[row][col], E.y[row][col]));
          vectors.push(v);
        }
      } else {
        for(let col=0; col<E.length; col++){
          const v=[]; for(let row=0; row<E.length; row++) v.push(new Complex(E[row][col],0)); vectors.push(v);
        }
      }
    }
    return {values, vectors};
  } else {
    // 2n x 2n real block
    const N = 2 * n;
    const R = numeric.rep([N,N], 0);
    for(let i=0;i<n;i++) for(let j=0;j<n;j++){
      const a = A[i][j];
      R[i][j] = a.re; R[i][j+n] = -a.im; R[i+n][j] = a.im; R[i+n][j+n] = a.re;
    }
    const eig = numeric.eig(R);
    const values = [];
    if(eig && eig.lambda && eig.lambda.x){
      for(let i=0;i<eig.lambda.x.length;i++) values.push(new Complex(eig.lambda.x[i], eig.lambda.y ? eig.lambda.y[i] : 0));
    }
    const vectors = [];
    if(eig && eig.E && eig.E.x && eig.E.y){
      const Ex = eig.E.x, Ey = eig.E.y;
      const cols = Ex[0].length;
      for(let col=0; col<cols; col++){
        const top=[], bottom=[];
        for(let row=0; row<n; row++){ top.push(new Complex(Ex[row][col], Ey[row][col])); }
        for(let row=n; row<2*n; row++){ bottom.push(new Complex(Ex[row][col], Ey[row][col])); }
        const v=[]; for(let k=0;k<n;k++) v.push(top[k].add(bottom[k].mul(new Complex(0,1))));
        vectors.push(v);
      }
    }
    return {values, vectors};
  }
}

/* Checks (sets/includes/types) */
function runChecks(M){
  const all=[]; const r=M.length, c=M[0].length;
  for(let i=0;i<r;i++) for(let j=0;j<c;j++) all.push(M[i][j]);

  const allIsInteger = all.every(v => v.isReal() && Math.abs(v.re - Math.round(v.re)) < 1e-9);
  const allIsNatural = allIsInteger && all.every(v => Number(v.re) >= 0);
  const allIsRational = all.every(v => v.isReal());
  const allIsReal = all.every(v => v.isReal());
  const anyComplex = all.some(v => !v.isReal());
  const anyPositive = all.some(v => (v.re > 1e-12));
  const anyNegative = all.some(v => (v.re < -1e-12));
  const anyZero = all.some(v => Math.abs(v.re) < 1e-12 && Math.abs(v.im) < 1e-12);

  const allIsPrime = all.length > 0 && all.every(v => {
    if(!v.isReal()) return false;
    const n = Math.round(v.re);
    if(Math.abs(v.re - n) > 1e-9) return false;
    if(n <= 1) return false;
    return isPrimeSafe(n);
  });

  setBadge('N', allIsNatural, 'set-badge'); setBadge('Z', allIsInteger, 'set-badge');
  setBadge('Q', allIsRational, 'set-badge'); setBadge('R', allIsReal, 'set-badge');
  setBadge('C', anyComplex || allIsReal, 'set-badge'); setBadge('P', allIsPrime, 'set-badge');

  setBadge('pos', anyPositive, 'incl-badge'); setBadge('neg', anyNegative, 'incl-badge');
  setBadge('zero', anyZero, 'incl-badge'); setBadge('i', anyComplex, 'incl-badge');

  const isRow = (r===1); const isCol = (c===1); const isSquare = (r===c); const isRect = !isSquare;
  const isDiagonal = isSquare && (()=> { for(let i=0;i<r;i++) for(let j=0;j<c;j++) if(i!==j && !(M[i][j].abs() < 1e-9)) return false; return true; })();
  const isScalar = isDiagonal && (()=>{ const val = M[0][0]; for(let i=1;i<r;i++) if(!M[i][i].eq(val)) return false; return true; })();
  const isTriangular = isSquare && (()=>{ let upper=true, lower=true; for(let i=0;i<r;i++) for(let j=0;j<c;j++){ if(i>j && !(M[i][j].abs() < 1e-9)) upper=false; if(i<j && !(M[i][j].abs() < 1e-9)) lower=false; } return upper || lower; })();
  const isNull = all.every(v => v.abs() < 1e-9);
  const isIdentity = isSquare && (()=>{ for(let i=0;i<r;i++) for(let j=0;j<c;j++){ if(i===j){ if(Math.abs(M[i][j].re - 1) > 1e-9 || Math.abs(M[i][j].im) > 1e-9) return false; } else { if(M[i][j].abs() > 1e-9) return false; } } return true; })();
  const isSymmetric = isSquare && (()=>{ for(let i=0;i<r;i++) for(let j=0;j<c;j++) if(!M[i][j].eq(M[j][i])) return false; return true; })();
  const isSkew = isSquare && (()=>{ for(let i=0;i<r;i++) if(Math.abs(M[i][i].abs()) > 1e-9) return false; for(let i=0;i<r;i++) for(let j=0;j<c;j++) if(!M[i][j].eq(M[j][i].neg())) return false; return true; })();

  setBadge('row', isRow, 'type-badge'); setBadge('column', isCol, 'type-badge'); setBadge('square', isSquare, 'type-badge');
  setBadge('rect', isRect, 'type-badge'); setBadge('diagonal', isDiagonal, 'type-badge'); setBadge('scalar', isScalar, 'type-badge');
  setBadge('triangular', isTriangular, 'type-badge'); setBadge('null', isNull, 'type-badge'); setBadge('identity', isIdentity, 'type-badge');
  setBadge('symmetric', isSymmetric, 'type-badge'); setBadge('skew', isSkew, 'type-badge');
}

function setBadge(id, on, cls){
  const el = document.querySelector(`.badge[data-id="${id}"]`);
  if(!el) return;
  if(on) el.classList.add('on'); else el.classList.remove('on');
}
function isPrimeSafe(n){ if(n<=1) return false; if(n<=3) return true; if(n%2===0) return false; const r=Math.floor(Math.sqrt(n)); for(let i=3;i<=r;i+=2) if(n%i===0) return false; return true; }

/* read parsed matrix */
function readMatrixParsed(){
  const r=state.rows, c=state.cols; const M=zerosComplex(r,c);
  for(let i=0;i<r;i++) for(let j=0;j<c;j++){ const raw = state.cells[i][j] ?? ''; M[i][j] = parseComplex(raw); }
  return M;
}

/* start */
window.addEventListener('DOMContentLoaded', init);
