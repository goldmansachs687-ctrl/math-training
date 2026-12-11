'use strict';
const main = document.querySelector('#main');
const overlay = document.querySelector('#overlay');
const tiers = {L1:'原版筑基', L2:'讲义拓展', L3:'联赛一试', L4:'二试附加'};
const origins = ['讲义原题', '练习册原题', 'AI变式补充', '拓展专项练', '二试附加挑战'];
const practiceTypes = {core:'讲义与练习册', variation:'变式练习', extension:'拓展练习', challenge:'二试选做'};
const difficultyNames = {L1:'L1 基础', L2:'L2 提高', L3:'L3 联赛一试', L4:'L4 二试选做'};
const storageKey = 'math-training-records-v1';
const cache = new Map();
let manifest, current, launchFocus, toastTimer, renderTicket = 0;
const hintStages = new Map();
const hintActions = ['看提示', '看第二条提示', '收起提示'];
const shownAnswers = new Set();
const markLabels = {mastered:['标记掌握','已掌握 ✓'], wrong:['加入错题本','移出错题本']};
const esc = value => String(value ?? '').replace(/[&<>"']/g, ch => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[ch]));
const keyFor = id => current.volume.id + '/' + current.lecture.id + '/' + id;
const safeKey = /^[a-z][a-z0-9_-]*\/[a-z][a-z0-9_-]*\/[a-z0-9_-]+$/;
function readRecords(obj) {
  if (!obj || obj.version !== 1 || !Array.isArray(obj.mastered) || !Array.isArray(obj.wrong)) throw Error();
  const keys = [...obj.mastered, ...obj.wrong];
  if (keys.length > 100000 || keys.some(k => typeof k !== 'string' || !safeKey.test(k)) || new Set(keys).size !== keys.length) throw Error();
  return {version:1, mastered:obj.mastered.slice(), wrong:obj.wrong.slice()};
}
let records = {version:1, mastered:[], wrong:[]};
try {
  const saved = localStorage.getItem(storageKey);
  if (saved) records = readRecords(JSON.parse(saved));
} catch { notice('本机学习记录未能读取，可从备份恢复。'); }
function save() {
  try { localStorage.setItem(storageKey,JSON.stringify(records)); return true; }
  catch { notice('当前浏览器无法保存，请在关闭前导出学习记录。'); return false; }
}
function notice(message) {
  clearTimeout(toastTimer);
  document.querySelector('#toast').textContent = message;
  toastTimer = setTimeout(() => document.querySelector('#toast').textContent = '', 3300);
}
function rich(text) {
  return String(text).split(/(\$\$[\s\S]*?\$\$|\$[^$]+?\$|\\\[[\s\S]*?\\\]|\\\([\s\S]*?\\\))/g).map((part,i) => {
    if (!(i%2)) return esc(part);
    const bracket = part.startsWith('\\');
    const display = part.startsWith('$$') || part.startsWith('\\[');
    const cut = bracket || display ? 2 : 1;
    return '<span class="formula"><span class="formula-scroll">' +
      katex.renderToString(part.slice(cut,-cut),{displayMode:display,throwOnError:true,trust:false,strict:'ignore',output:'htmlAndMathml'}) +
      '</span><span class="formula-cue" aria-hidden="true">↔ 横滑查看完整公式</span></span>';
  }).join('');
}
let formulaFrame = 0;
function updateFormulaOverflow() {
  if (formulaFrame) return;
  formulaFrame = requestAnimationFrame(() => {
    formulaFrame = 0;
    const measurements = Array.from(main.querySelectorAll('.formula-scroll'), box =>
      [box, box.clientWidth > 0 && box.scrollWidth > box.clientWidth + 1]);
    for (const [box, wide] of measurements) {
      if (box.parentElement.classList.contains('formula-wide') === wide) continue;
      box.parentElement.classList.toggle('formula-wide', wide);
      if (wide) {
        box.tabIndex = 0;
        box.setAttribute('role', 'group');
        box.setAttribute('aria-label', '公式，可横向滚动');
      } else {
        box.removeAttribute('tabindex');
        box.removeAttribute('role');
        box.removeAttribute('aria-label');
      }
    }
  });
}
async function readLocalFile(path) {
  if (!/^\.\/data\/(?:manifest|[a-z][a-z0-9_-]*\/[a-z][a-z0-9_-]*)\.json$/.test(path)) {
    throw Error('本地课程数据路径无效');
  }
  return new Promise((resolve, reject) => {
    const script = document.createElement('script');
    script.onload = () => {
      const data = script.mathTrainingData;
      script.remove();
      if (data) resolve(data);
      else reject(Error('本地课程数据为空'));
    };
    script.onerror = () => {
      script.remove();
      reject(Error('本地课程数据未能读取'));
    };
    script.src = path.replace(/\.json$/, '.local.js');
    document.head.append(script);
  });
}

function readFile(path) {
  if (!cache.has(path)) {
    const pending = location.protocol === 'file:' ? readLocalFile(path) :
      fetch(path, {cache:'no-cache'}).then(response => {
        if (!response.ok) throw Error('文件读取失败');
        return response.json();
      });
    cache.set(path, pending.catch(error => {
      cache.delete(path);
      throw error;
    }));
  }
  return cache.get(path);
}
function getRoute() {
  const [path,query] = location.hash.slice(1).split('?');
  const [vol,lec] = (path || 'map').split('/');
  return {vol, lec, params:new URLSearchParams(query)};
}
function lessonLink(view, {tab='core',tier='',ext='',qid='',read=''} = {}) {
  const p = new URLSearchParams();
  if (view !== 'knowledge' || tab !== 'core' || tier || ext) p.set('view',view);
  if (tab !== 'core') p.set('tab',tab);
  if (tier) p.set('tier',tier);
  if (ext) p.set('ext',ext);
  if (qid) p.set('q',qid);
  if (read) p.set('read',read);
  return '#'+current.volume.id+'/'+current.lecture.id+(p.toString()?'?'+p:'');
}
function routeLink(tab, tier, ext, qid) {
  return lessonLink('practice', {tab,tier,ext,qid});
}
function jump(href) {
  if (location.hash === href) renderRoute();
  else location.hash = href;
}
function axisArt() {
  const ticks = Array.from({length:9},(_,i) => {
    const x=34+i*42, n=i-4;
    return '<path d="M'+x+' 100v9"/><text x="'+x+'" y="133">'+(n<0?'−'+(-n):n)+'</text>';
  }).join('');
  return '<div class="axis-art"><svg role="img" aria-label="数轴上负二到三的距离为五" viewBox="0 20 410 140"><g fill="none" stroke="#c7dbc5" stroke-width="1.5"><path d="M12 100H389m-8-5 8 5-8 5"/><g fill="#dce7d6" stroke-width=".6" font-family="Georgia,serif" font-size="16" text-anchor="middle">'+ticks+'</g><path d="M118 97C142 40 280 40 328 97" stroke="#edc57b" stroke-dasharray="4 5"/><g fill="#f4c777" stroke="#f4c777"><circle cx="118" cy="100" r="4"/><circle cx="328" cy="100" r="4"/></g></g><text x="224" y="46" fill="#f5d89b" font-family="Georgia,serif" font-size="19" text-anchor="middle">|3 − (−2)| = 5</text></svg></div>';
}
function backupTools() {
  return '<div class="backup"><button class="neutral" data-act="export">导出记录</button><button class="neutral" data-act="import">导入记录</button><input hidden type="file" id="records-file" accept=".json,application/json"></div>';
}
function home(volume) {
  const chapters = [...new Set(volume.lectures.map(l=>l.chapter))];
  const ready = volume.lectures.filter(l=>l.status==='ready');
  const mastered = new Set(records.mastered);
  const wrong = new Set(records.wrong);
  let regularTotal = 0, regularDone = 0, optionalDone = 0, wrongCount = 0;
  for (const lecture of ready) {
    const prefix = volume.id + '/' + lecture.id + '/';
    regularTotal += lecture.stats.regular_ids.length;
    for (const id of lecture.stats.regular_ids) {
      if (mastered.has(prefix + id)) regularDone++;
      if (wrong.has(prefix + id)) wrongCount++;
    }
    for (const id of lecture.stats.optional_ids) {
      if (mastered.has(prefix + id)) optionalDone++;
      if (wrong.has(prefix + id)) wrongCount++;
    }
  }
  const progress = regularTotal ? Math.round(100 * regularDone / regularTotal) : 0;
  const chapterStart = volume.chapter_start ?? 1;
  const chapterBlock = (chapter,i) => '<section class="chapter" id="chapter-'+i+'"><h2 class="section-title"><small>第 '+(chapterStart+i)+' 章</small>'+esc(chapter)+'</h2>'+
    volume.lectures.filter(l=>l.chapter===chapter).map(l=>{
      const no = String(l.number).padStart(2,'0');
      if (l.status!=='ready') return '<div class="soon"><span class="num">'+no+'</span><strong>'+esc(l.title)+'</strong><span class="status">即将更新</span></div>';
      const st=l.stats;
      const legend=Object.keys(tiers).map(t=>'<span title="'+tiers[t]+'"><i class="c-'+t+'"></i>'+t+' · '+st.tiers[t]+'</span>').join('');
      return '<a class="lecture" href="#'+volume.id+'/'+l.id+'"><div class="lecture-top"><span class="meta">第 '+no+' 讲</span><span class="tag">已上线</span></div><h3 class="lect-title">'+esc(l.title)+'</h3><div class="fine">'+st.total+' 道训练题 · 含 '+st.extensions+' 个讲义外拓展</div><div class="lecture-foot"><div class="tierblock"><div class="tierbar">'+Object.keys(tiers).map(t=>'<i class="c-'+t+'" style="flex:'+st.tiers[t]+'"></i>').join('')+'</div><div class="legend">'+legend+'</div></div><span class="cta">开始学习 →</span></div></a>';
    }).join('')+'</section>';
  const selector = manifest.volumes.length>1 ? '<select id="volume" aria-label="选择期数">'+manifest.volumes.map(v=>'<option value="'+esc(v.id)+'" '+(v===volume?'selected':'')+'>'+esc(v.title)+'</option>').join('')+'</select>' : '';
  main.innerHTML='<section class="hero"><div class="hero-copy"><div class="overline">初中数学竞赛 · '+esc(volume.title)+'</div><h1>课程地图</h1><p>'+chapters.length+' 个篇章　/　'+volume.lectures.length+' 讲课程　/　已开放 '+ready.length+' 讲</p>'+selector+'</div>'+axisArt()+'</section><div class="layout"><div>'+chapters.map(chapterBlock).join('')+'</div><aside><section class="panel"><h2>本期学习记录</h2><div class="metrics"><div><strong>'+regularDone+'</strong><small>常规已掌握</small></div><div><strong>'+wrongCount+'</strong><small>待订正</small></div></div><div class="track"><i style="width:'+progress+'%"></i></div><p class="fine">常规进度 '+regularDone+' / '+regularTotal+' 道 · 选做已掌握 '+optionalDone+' 道</p>'+backupTools()+'</section><section class="panel aside-nav"><h2>篇章索引</h2>'+chapters.map((c,i)=>'<button class="jump" data-act="chapter" data-id="'+i+'">'+esc(c)+' <span aria-hidden="true">↘</span></button>').join('')+'</section></aside></div>';
}
function hintBlock(q, stage) {
  const labels = q.tier === 'L4'
    ? ['提示 1 · 破题方向', '提示 2 · 关键一步']
    : ['提示 1 · 核心模型', '提示 2 · 关键第一步'];
  return [q.level1_hint, q.level2_hint].slice(0, stage).map((hint, i) =>
    '<section class="hint-body"><h4>' + labels[i] + '</h4><div class="text">' + rich(hint) + '</div></section>'
  ).join('');
}

function answerBlock(q) {
  const figures = (q.answer_figures || []).map(figure =>
    pictureButton(figure.image_path, figure.alt, figure.caption)
  ).join('');
  return '<h4>答案</h4><div class="text">' + rich(q.answer) + '</div>' +
    figures +
    '<h4>' + (q.tier === 'L4' ? '分步证明' : '分步解析') +
    '</h4><div class="text">' + rich(q.level3_solution) + '</div>';
}

function questionHelp(q, instanceId) {
  const key = keyFor(instanceId);
  const stage = hintStages.get(key) || 0;
  const shown = shownAnswers.has(key);
  const id = esc(instanceId);
  return '<div class="question-help"><div class="help-controls">' +
    '<button data-act="hint" aria-controls="hints-' + id + '" aria-expanded="' + (stage > 0) + '">' +
    hintActions[stage] + '</button>' +
    '<button class="answer-toggle" data-act="answer" aria-controls="answer-' + id + '" aria-expanded="' + shown + '">' +
    (shown ? '收起答案与解析' : '看答案与解析') + '</button></div>' +
    '<div class="answer-body" id="answer-' + id + '"' + (shown ? '' : ' hidden') + '>' +
    (shown ? answerBlock(q) : '') + '</div>' +
    '<div id="hints-' + id + '">' + hintBlock(q, stage) + '</div></div>';
}
function marks(q) {
  const key = keyFor(q.id);
  return Object.entries(markLabels).map(([field, labels]) => {
    const on = records[field].includes(key);
    return '<button aria-pressed="' + on + '" data-act="' + field + '">' + labels[+on] + '</button>';
  }).join('');
}
function card(q) {
  return questionCard(q, 'q-' + q.id);
}

function questionCard(q, instanceId, supplementary = false) {
  const oi=origins.indexOf(q.origin_tag);
  const {number} = current.questionIndex.get(q.id);
  const relatedId = !supplementary && q.related_ids.length ? 'related-panel-' + q.id : '';
  return '<article class="qcard" tabindex="-1" id="'+esc(instanceId)+'" data-q="'+esc(q.id)+'"><div class="badges"><span class="badge o'+oi+'">'+esc(q.origin_tag)+'</span><span class="badge '+q.tier+'">'+q.tier+' '+tiers[q.tier]+'</span></div><h3><span class="question-number">'+number+'</span>'+esc(q.title)+'</h3><div class="tags">'+q.model_tags.map(t=>'<span>'+esc(t)+'</span>').join('')+'</div><div class="problem text">'+rich(q.stem)+'</div>'+
    (q.image_path ? pictureButton(q.image_path, q.title + '题图',
      (q.source_ref || '数轴示意图').replace(/PDF/g, '电子版')) : '') +
    questionHelp(q, instanceId) + '<div class="actions"><span class="actions-marks">'+marks(q)+'</span>'+
    (relatedId ? '<button data-act="related" aria-expanded="false" aria-controls="' +
      esc(relatedId) + '">练一道同模型题</button>' : '') +
    '<button class="coach" data-act="coach">复制本题问豆包 / DeepSeek</button></div>' +
    (relatedId ? '<section class="related-panel" id="' + esc(relatedId) + '" aria-labelledby="related-title-' +
      esc(q.id) + '" hidden></section>' : '') + '</article>';
}
function extensionCard(e) {
  return '<article class="ext" id="ext-'+esc(e.id)+'"><h3>'+esc(e.title)+'</h3><div class="text">'+rich(e.motivation)+'</div><details><summary>查看原理推导与示范例题</summary><div class="ext-body"><h4>原理推导</h4><div class="text">'+rich(e.derivation)+'</div><h4>示范例题</h4><div class="text">'+rich(e.example)+'</div></div></details><button class="solid" data-act="practice" data-id="'+esc(e.id)+'">立刻刷这 '+e.practice_ids.length+' 道配套专项练 →</button></article>';
}
function chooseTab(q) {
  switch (q.origin_tag) {
    case '二试附加挑战': return 'challenge';
    case '拓展专项练': return 'extension';
    case 'AI变式补充': return 'variation';
    default: return 'core';
  }
}
function questionLink(q) {
  return routeLink(chooseTab(q), '', q.extension_id, q.id);
}
function regularDoneInLesson() {
  return current.data.questions.filter(q => q.tier !== 'L4' && records.mastered.includes(keyFor(q.id))).length;
}
const bookLabels = {handout: '讲义', workbook: '练习册'};

function studyLink(view, read) {
  const {tab, tier, ext} = current;
  return lessonLink(view, tab === 'review' ? {read} : {tab,tier,ext:ext?.id,read});
}

function pictureButton(src, alt, caption, reading = false) {
  const size = current.lecture.stats.image_sizes?.[src.split('/').pop()];
  const [width, height] = size?.split('x') || [];
  const dimensions = width && height ? ' width="' + esc(width) + '" height="' + esc(height) + '"' : '';
  return '<button class="photo' + (reading ? ' book-photo' : '') + '" data-act="' +
    (reading ? 'book-zoom' : 'zoom') + '">' +
    '<img loading="lazy" src="' + esc(src) + '" alt="' + esc(alt) + '"' + dimensions + '>' +
    '<span>' + esc(caption) + ' · 点击放大 ↗</span></button>';
}

function lessonHeading(active) {
  const {volume, lecture} = current;
  const links = [
    ['knowledge', '知识点', studyLink('knowledge')],
    ['practice', '题目练习', studyLink('practice')],
    ['summary', '方法总结', studyLink('summary')]
  ];
  return '<div class="lesson-utilities"><a class="crumb" href="#map?vol=' + esc(volume.id) + '">← 本期课程</a>' +
    '<a class="crumb" id="lesson-nav-review" data-lesson-control href="' + esc(routeLink('review')) + '"' +
    (active === 'review' ? ' aria-current="page"' : '') + '>错题本</a></div>' +
    '<header class="lesson-heading"><div><p class="fine">' + esc(volume.title) + ' · 第 ' + lecture.number +
    ' 讲</p><h1>' + esc(lecture.title) + '</h1></div>' +
    '<p class="lesson-count">已掌握 <strong id="master-count">' + regularDoneInLesson() + '</strong> / ' +
    lecture.stats.regular_ids.length + ' 道</p></header>' +
    '<nav class="lesson-nav" aria-label="本讲导航">' + links.map(([id, name, href]) =>
      '<a id="lesson-nav-' + id + '" data-lesson-control href="' + esc(href) + '"' +
      (id === active ? ' aria-current="page"' : '') + '>' + name + '</a>').join('') + '</nav>';
}

function blocksHTML(blocks) {
  return blocks.map(b => {
    if (b.image_path) return pictureButton(b.image_path, b.caption, b.caption, true);
    if (b.note) return '<aside class="book-note"><strong>编校说明</strong><div class="text">' + rich(b.note) + '</div></aside>';
    return '<div class="book-paragraph text">' + rich(b.text) + '</div>';
  }).join('');
}

function sourceLabel(book, blocks) {
  const pages = [...new Set(blocks.map(b => b.page))];
  const range = pages.length === 1 ? pages[0] : pages[0] + '–' + pages[pages.length - 1];
  return bookLabels[book] + ' · 电子版第 ' + range + ' 页';
}

function readerSection(book, item) {
  const link = item.related_extension ? current.data.extensions.find(e => e.id === item.related_extension) : null;
  return '<details class="reader-section" id="read-' + esc(item.id) + '"><summary>' + esc(item.title) +
    '</summary><div class="reader-body"><small class="fine">' + sourceLabel(book, item.blocks) + '</small>' +
    blocksHTML(item.blocks) + (link ? '<aside class="related-reading"><p>' + esc(item.connection) +
      '</p><a class="neutral" href="' + esc(routeLink('extension') + '&openext=' + link.id) +
      '">接着学 · ' + esc(link.title) + ' →</a></aside>' : '') + '</div></details>';
}

function knowledgePage(selected) {
  const {data} = current;
  const maps = data.original_readings.filter(a => a.kind === 'map');
  const sections = data.knowledge_guide.map(group =>
    '<section id="read-' + esc(group.id) + '" class="reader-group"><h2>' + esc(group.title) + '</h2>' +
    group.sections.map(item => readerSection(group.book, item)).join('') + '</section>');
  const panels = [];
  for (const [kind, title] of [['guide', '讲义知识导航'], ['reading', '原书趣味阅读']]) {
    const items = data.original_readings.filter(a => a.kind === kind);
    if (items.length) panels.push('<section class="reader-group"><h2>' + title + '</h2>' +
      items.map(a => readerSection(a.book, a)).join('') + '</section>');
  }
  const originalPages = [];
  for (const [book, record] of Object.entries(data.source_inventory.books)) {
    for (const p of record.pages.filter(p => p.facsimile)) {
      const caption = bookLabels[book] + '第 ' + p.page + ' 页';
      originalPages.push('<button class="neutral" data-act="scan" data-book="' + esc(book) +
        '" data-page="' + p.page + '">' + caption + '</button>');
    }
  }
  const originalScans = originalPages.length ? '<details class="reader-section"><summary>逐页核对原图</summary>' +
    '<div class="book-links reader-body">' + originalPages.join('') + '</div></details>' : '';
  const jumpLinks = data.knowledge_guide.map(g => [g.id, g.title]);
  for (const a of data.original_readings.filter(a => a.kind === 'reading')) jumpLinks.push([a.id, a.title]);
  main.innerHTML = '<div class="lesson-body">' + lessonHeading('knowledge') +
    '<section class="knowledge-panel" aria-labelledby="knowledge-title">' +
    '<h2 id="knowledge-title">本讲知识点</h2>' +
    data.handout_summary.map(s => '<h3>' + esc(s.title) + '</h3><div class="text">' + rich(s.content) + '</div>').join('') +
    '</section><div class="lesson-next"><a class="solid" href="' + esc(studyLink('practice')) +
    '">开始练习 →</a></div>' +
    '<details class="reader-section" id="read-textbook"><summary>原书讲义与阅读</summary><div class="reader-body">' +
    maps.map(a => '<section class="reader-map"><h2>' + esc(a.title) + '</h2>' +
      '<small class="fine">' + sourceLabel(a.book, a.blocks) + '</small>' + blocksHTML(a.blocks) + '</section>').join('') +
    '<nav class="book-links book-toc" aria-label="阅读目录">' + jumpLinks.map(([id, title]) =>
      '<a class="neutral" href="' + esc(studyLink('knowledge',id)) + '">' + esc(title) + '</a>').join('') + '</nav>' +
    sections.join('') + panels.join('') + originalScans + '</div></details></div>';
  const target = document.getElementById('read-' + selected);
  if (target) {
    const textbook = target.closest('#read-textbook');
    if (textbook) textbook.open = true;
    if (target.tagName === 'DETAILS') target.open = true;
    target.scrollIntoView({block:'start'});
  } else window.scrollTo(0, 0);
}

function methodPage() {
  const {data, questionIndex} = current;
  const methods = data.method_summary || [];
  const covered = new Set(methods.flatMap(method => method.question_ids)).size;
  const cards = methods.map(method =>
    '<article class="method-card"><h3>' + esc(method.title) + '</h3><dl class="method-explanation">' +
    (method.when ? '<dt>什么时候用</dt><dd class="text">' + rich(method.when) + '</dd>' : '') +
    '<dt>具体怎么做</dt><dd class="text">' + rich(method.content) +
    '</dd></dl><div class="method-questions"><span>对应题目</span><ul>' + method.question_ids.map(id => {
      const {question, number} = questionIndex.get(id);
      return '<li><a data-question-ref="' + esc(id) + '" href="' + esc(questionLink(question)) +
        '" aria-label="' + esc(number + ' · ' + question.title) + '">' + number + '</a></li>';
    }).join('') + '</ul></div></article>'
  ).join('');
  main.innerHTML = '<div class="lesson-body">' + lessonHeading('summary') +
    '<section class="method-summary" aria-labelledby="method-title"><h2 id="method-title">本讲方法总结</h2>' +
    (cards ? '<p class="fine">覆盖 ' + covered + ' / ' + data.questions.length + ' 道题 · ' +
      methods.length + ' 种做法</p>' + cards : '<div class="empty">本讲的方法总结尚未整理。</div>') +
    '</section></div>';
  window.scrollTo(0, 0);
}

function practiceToolbar(count) {
  const {tab, tier} = current;
  const option = (id, label, selected) => '<option value="' + id + '"' +
    (id === selected ? ' selected' : '') + '>' + label + '</option>';
  const typeControl = tab === 'review' ? '' :
    '<select class="practice-type" id="practice-type" data-lesson-control aria-label="题目类型">' +
    Object.entries(practiceTypes).map(([id, label]) => option(id, label, tab)).join('') + '</select>';
  const difficulties = Object.entries(difficultyNames).filter(([id]) => id !== 'L4' || tab === 'review');
  const difficultyControl = tab === 'challenge' ? '' :
    '<select id="practice-tier" data-lesson-control aria-label="难度筛选">' +
    option('', '全部难度', tier) + difficulties.map(([id, label]) => option(id, label, tier)).join('') + '</select>';
  return '<div class="practice-toolbar"><div class="practice-controls">' + typeControl + difficultyControl +
    '</div><p class="fine" data-practice-count>' + count + '</p></div>';
}

function practiceRows() {
  const {data, tab, tier, ext} = current;
  return data.questions.filter(q => (!tier || q.tier === tier) &&
    (tab === 'review' ? records.wrong.includes(keyFor(q.id)) : chooseTab(q) === tab) &&
    (!ext || ext.practice_ids.includes(q.id)));
}

function lesson() {
  const {data, tab, tier, ext} = current;
  const rows = practiceRows();
  const overview = tab === 'extension' && !ext;
  const count = overview ? data.extensions.length + ' 个专题' : (tab === 'review' ? '待订正 ' : '') + rows.length + ' 道题';
  let body;
  if (tab === 'review') {
    body = '<div id="review-questions">' + rows.map(card).join('') +
      '<div class="empty" id="review-empty" tabindex="-1"' + (rows.length ? ' hidden' : '') + '>' +
      (tier ? '这个难度暂无题目。' : '做题时点击“加入错题本”，就能在这里复习。') + '</div></div>';
  } else if (overview) {
    body = data.extensions.map(extensionCard).join('') || '<div class="empty">本讲暂无拓展专题。</div>';
    if (tier) {
      body += '<div class="bar-head"><h2>配套练习 · ' + rows.length + ' 道题</h2></div>';
      body += rows.map(card).join('') || '<div class="empty">这个难度暂无配套练习。</div>';
    }
  } else {
    body = ext ? '<div class="bar-head"><h2>' + esc(ext.title) +
      '</h2><button data-act="back-ext">全部专题</button></div>' : '';
    body += rows.map(card).join('') || '<div class="empty">这个难度暂无题目。</div>';
  }
  if (tab === 'challenge') body = '<p class="fine">选做题不计入本讲进度。</p>' + body;
  main.innerHTML = '<div class="lesson-body">' + lessonHeading(tab === 'review' ? 'review' : 'practice') +
    practiceToolbar(count) + body + (tab === 'review' ?
      '<section class="panel"><h2>学习记录备份</h2>' + backupTools() + '</section>' :
      '<div class="lesson-next"><a class="solid" href="' + esc(studyLink('summary')) + '">查看方法总结 →</a></div>') + '</div>';
}
async function renderRoute() {
  const ticket=++renderTicket;
  hideOverlay(false);
  try {
    if (!manifest) manifest=await readFile('./data/manifest.json');
    if(ticket!==renderTicket) return;
    if (!location.hash) {
      const ready = manifest.volumes.flatMap(volume => volume.lectures
        .filter(lecture => lecture.status === 'ready')
        .map(lecture => volume.id + '/' + lecture.id));
      if (ready.length === 1) history.replaceState(null, '', '#' + ready[0]);
    }
    const {vol,lec,params}=getRoute();
    const volume=manifest.volumes.find(v=>v.id===(lec?vol:params.get('vol')))||manifest.volumes[0];
    const lecture=vol===volume.id && volume.lectures.find(l=>l.id===lec && l.status==='ready');
    if (!lecture) {
      current=null;
      document.title='课程地图 · 竞赛数学训练手册';home(volume);window.scrollTo(0,0);return;
    }
    if (!cache.has(lecture.data_path)) main.innerHTML='<p class="loading">正在打开本讲训练…</p>';
    const data=await readFile(lecture.data_path);
    if(ticket!==renderTicket) return;
    const requestedTab = params.get('tab');
    const tab = requestedTab === 'review' || Object.prototype.hasOwnProperty.call(practiceTypes, requestedTab) ? requestedTab : 'core';
    const requestedTier = params.get('tier');
    const tier = tab !== 'challenge' && Object.prototype.hasOwnProperty.call(tiers, requestedTier) &&
      (requestedTier !== 'L4' || tab === 'review') ? requestedTier : '';
    const ext=tab==='extension' && data.extensions.find(e=>e.id===params.get('ext'));
    const read = params.get('read');
    const view = params.get('view');
    const legacyPractice = ['tab','tier','ext','openext','q'].some(param => params.has(param));
    const summary = view === 'summary' || read === 'summary';
    const knowledge = view === 'knowledge' || params.has('read') || (view !== 'practice' && !legacyPractice);
    const questionIndex = new Map(data.questions.map((question,i) => [
      question.id, {question, number:'第 ' + String(i+1).padStart(2,'0') + ' 题'}
    ]));
    current={volume,lecture,data,tab,tier,ext,questionIndex};
    document.title=(summary ? '方法总结' : knowledge ? '知识点' : tab === 'review' ? '错题本' : '题目练习') + ' · ' + lecture.title;
    const controlId = document.activeElement?.matches('[data-lesson-control]') ? document.activeElement.id : '';
    if (summary) methodPage();
    else if (knowledge) knowledgePage(read);
    else lesson();
    document.getElementById(controlId)?.focus({preventScroll:true});
    if (summary || knowledge) return;
    const extension = tab === 'extension' && document.getElementById('ext-' + params.get('openext'));
    if (extension) {
      extension.querySelector('details').open = true;
      extension.scrollIntoView({block:'start'});
      return;
    }
    const target=document.getElementById('q-'+params.get('q'));
    if(target){target.focus({preventScroll:true});target.scrollIntoView({block:'start'});}
    else window.scrollTo(0,0);
  } catch(err) {
    if(ticket!==renderTicket) return;
    const message = location.protocol === 'file:' ?
      '本地课程暂时无法打开，请确认首页和 data 文件夹都在完整的发布目录中。' :
      '课程暂时无法打开，请重新载入。';
    main.innerHTML='<div class="empty">'+message+'<p><button class="neutral" data-act="retry">重新打开</button></p></div>';
    console.error(err);
  }
}
function showOverlay(inner, trigger, label, controls = '') {
  launchFocus=trigger;
  overlay.innerHTML='<div class="overlay-controls">' + controls +
    '<button class="close" data-act="close">关闭 ×</button></div>' + inner;
  overlay.hidden=false;overlay.setAttribute('role','dialog');overlay.setAttribute('aria-modal','true');
  overlay.setAttribute('aria-label', label);
  main.inert=true;document.querySelector('.mast').inert=true;
  document.body.style.overflow='hidden';overlay.querySelector('.close').focus();
}
function showImage(src, alt, trigger, label) {
  showOverlay('<div class="zoom" role="region" aria-label="图片预览" tabindex="0"><img src="' +
    esc(src) + '" alt="' + esc(alt) + '"></div>', trigger, label,
    '<button data-act="image-size">原图大小</button>');
}
function hideOverlay(restore=true) {
  overlay.hidden=true;overlay.innerHTML='';main.inert=false;document.querySelector('.mast').inert=false;
  document.body.style.overflow='';
  if(restore && launchFocus && launchFocus.isConnected) launchFocus.focus();
}
function manualCopy(text,trigger) {
  showOverlay('<div class="sheet"><h3>长按全选并复制</h3><textarea readonly aria-label="本题追问内容">'+esc(text)+'</textarea></div>',trigger,'复制本题');
  overlay.querySelector('textarea').select();
}
async function coach(q,trigger) {
  const prompt=['请做我的初中数学竞赛教练。每轮只问一个能让我继续思考的问题，等我回答再继续。','先问我已知条件、目标或已经尝试的步骤。卡住时只给最小提示。即使我要求直接给答案，也请继续引导我自己推导。不要提前给出选项、最终数值或完整解法。等我交出答案后，再逐步检查。',current.lecture.title+' · '+q.title,q.stem,q.image_path?'本题附图；若你无法看到图，请先请我上传原图或描述刻度与标记。':''].filter(Boolean).join('\n\n');
  try {
    if(!navigator.clipboard) throw Error();
    await navigator.clipboard.writeText(prompt);
  } catch {
    const box=document.createElement('textarea');
    box.value=prompt;box.readOnly=true;box.style.cssText='position:fixed;top:0;left:0;opacity:0';
    document.body.append(box);box.focus();box.select();box.setSelectionRange(0,box.value.length);
    let ok=false;try {ok=document.execCommand('copy');} catch {}
    box.remove();
    if(!ok){manualCopy(prompt,trigger);return;}
    trigger.focus({preventScroll:true});
  }
  notice('已复制，打开豆包或 DeepSeek 即可粘贴。');
}
function exportRecords() {
  const url=URL.createObjectURL(new Blob([JSON.stringify(records,null,2)],{type:'application/json'}));
  const link=document.createElement('a');link.href=url;link.download='数学训练学习记录.json';
  document.body.append(link);link.click();link.remove();setTimeout(()=>URL.revokeObjectURL(url),60000);
}
function updateReviewList(q) {
  const rows = practiceRows();
  const index = rows.findIndex(question => question.id === q.id);
  const shown = document.getElementById('q-' + q.id);
  const empty = document.getElementById('review-empty');
  empty.hidden = rows.length > 0;
  if (index < 0 && shown) {
    const hadFocus = shown.contains(document.activeElement);
    const next = shown.nextElementSibling;
    const fallback = next === empty && empty.hidden ? shown.previousElementSibling : next;
    shown.remove();
    if (hadFocus) fallback?.focus();
  } else if (index >= 0 && !shown) {
    const next = rows[index + 1];
    const before = next ? document.getElementById('q-' + next.id) : empty;
    before.insertAdjacentHTML('beforebegin', card(q));
  }
  document.querySelector('[data-practice-count]').textContent = '待订正 ' + rows.length + ' 道题';
}

function updateMark(q,field) {
  const k=keyFor(q.id),on=!records[field].includes(k);
  records[field]=records[field].filter(v=>v!==k);
  if(on) {
    records[field].push(k);
    const other=field==='mastered'?'wrong':'mastered';
    records[other]=records[other].filter(v=>v!==k);
  }
  save();
  if (current.tab === 'review') updateReviewList(q);
  for (const button of main.querySelectorAll('.actions-marks button')) {
    if (button.closest('[data-q]').dataset.q !== q.id) continue;
    const mark = button.dataset.act;
    const pressed = records[mark].includes(k);
    button.setAttribute('aria-pressed', String(pressed));
    button.textContent = markLabels[mark][+pressed];
  }
  document.querySelector('#master-count').textContent = regularDoneInLesson();
}

function closeRelated(panel) {
  const trigger = panel.parentElement.querySelector(':scope > .actions [data-act="related"]');
  panel.hidden = true;
  trigger.textContent = '练一道同模型题';
  trigger.setAttribute('aria-expanded', 'false');
  trigger.focus({preventScroll:true});
  const top = Number(panel.dataset.returnTop);
  if (top >= 0 && top + trigger.offsetHeight <= window.innerHeight) {
    window.scrollBy(0, trigger.getBoundingClientRect().top - top);
  }
  trigger.scrollIntoView({block:'nearest'});
}

function renderRelated(q, panel, index) {
  const dest = current.questionIndex.get(q.related_ids[index])?.question;
  if (!dest) return false;
  const {number} = current.questionIndex.get(q.id);
  const returnButton = '<button class="neutral related-return" data-act="close-related">返回原题</button>';
  const nextButton = q.related_ids.length > 1
    ? '<button class="neutral related-next" data-act="next-related">换一道（' +
      (index + 1) + '/' + q.related_ids.length + '）</button>'
    : '';
  panel.dataset.relatedIndex = index;
  panel.innerHTML = '<header class="related-header"><h4 id="related-title-' + esc(q.id) + '" tabindex="-1">' +
    number + '的同模型练习</h4><div class="related-controls">' + nextButton + returnButton + '</div></header>' +
    questionCard(dest, 'supplement-q-' + q.id + '-' + dest.id, true) + returnButton;
  return true;
}

function toggleRelated(q, trigger) {
  const panel = document.getElementById(trigger.getAttribute('aria-controls'));
  if (!panel.hidden) return closeRelated(panel);
  if (!panel.firstElementChild && !renderRelated(q, panel, 0)) return;
  panel.dataset.returnTop = trigger.getBoundingClientRect().top;
  trigger.textContent = '收起同模型题';
  trigger.setAttribute('aria-expanded', 'true');
  panel.hidden = false;
  const title = panel.querySelector('.related-header h4');
  title.focus({preventScroll:true});
  title.scrollIntoView({block:'start'});
}

document.addEventListener('click',event=>{
  const button=event.target.closest('[data-act]');
  if(!button) {if(event.target===overlay) hideOverlay();return;}
  const action=button.dataset.act, id=button.dataset.id;
  if(action==='chapter') return document.getElementById('chapter-'+id).scrollIntoView();
  if(action==='retry') return renderRoute();
  if(action==='import') return document.querySelector('#records-file').click();
  if(action==='export') return exportRecords();
  if(action==='close') return hideOverlay();
  if(action==='image-size') {
    const view = overlay.querySelector('.zoom');
    const image = view.querySelector('img');
    const height = image.getBoundingClientRect().height;
    const readingPosition = height ? view.scrollTop / height : 0;
    const originalSize = view.classList.toggle('original-size');
    button.textContent = originalSize ? '适应宽度' : '原图大小';
    view.scrollTo(0, readingPosition * image.getBoundingClientRect().height);
    return;
  }
  if(!current) return;
  if(action==='close-related') return closeRelated(button.closest('.related-panel'));
  if (action === 'zoom' || action === 'book-zoom') {
    const img = button.querySelector('img');
    return showImage(img.getAttribute('src'), img.alt, button, '放大图片');
  }
  if (action === 'scan') {
    const book = button.dataset.book;
    const row = current.data.source_inventory.books[book].pages.find(p => p.page === Number(button.dataset.page));
    return showImage(row.facsimile, button.textContent, button, '放大原书图文');
  }
  if(action==='practice') return jump(routeLink('extension','',id));
  if(action==='back-ext') return jump(routeLink('extension'));
  const article=button.closest('[data-q]');
  const q=current.questionIndex.get(article?.dataset.q)?.question;
  if(!q) return;
  if (action === 'hint') {
    const key = keyFor(article.id);
    const stage = ((hintStages.get(key) || 0) + 1) % hintActions.length;
    hintStages.set(key, stage);
    button.textContent = hintActions[stage];
    button.setAttribute('aria-expanded', String(stage > 0));
    document.getElementById(button.getAttribute('aria-controls')).innerHTML = hintBlock(q, stage);
  } else if (action === 'answer') {
    const key = keyFor(article.id);
    const shown = !shownAnswers.has(key);
    const panel = document.getElementById(button.getAttribute('aria-controls'));
    if (shown) shownAnswers.add(key);
    else shownAnswers.delete(key);
    button.textContent = shown ? '收起答案与解析' : '看答案与解析';
    button.setAttribute('aria-expanded', String(shown));
    panel.hidden = !shown;
    panel.innerHTML = shown ? answerBlock(q) : '';
  } else if(action==='mastered'||action==='wrong') updateMark(q,action);
  else if(action==='coach') coach(q,button);
  else if(action==='related') toggleRelated(q,button);
  else if(action==='next-related') {
    const panel = button.closest('.related-panel');
    const nextIndex = (Number(panel.dataset.relatedIndex) + 1) % q.related_ids.length;
    if (renderRelated(q, panel, nextIndex)) {
      panel.querySelector('[data-act="next-related"]').focus({preventScroll:true});
    }
  }
});
document.addEventListener('change',async event=>{
  if(event.target.id==='volume') return jump('#map?vol='+event.target.value);
  if(current && event.target.id==='practice-type') return jump(routeLink(event.target.value));
  if(current && event.target.id==='practice-tier') return jump(routeLink(current.tab,event.target.value,current.ext?.id));
  if(event.target.id!=='records-file') return;
  const file=event.target.files[0];if(!file) return;
  try {
    if(file.size>6*1024*1024) throw Error();
    const incoming=readRecords(JSON.parse(await file.text()));
    // Imported marks win for matching questions; unrelated local records survive.
    const replaced=new Set([...incoming.wrong,...incoming.mastered]);
    for(const field of ['wrong','mastered']) records[field]=records[field].filter(k=>!replaced.has(k)).concat(incoming[field]);
    const stored=save();await renderRoute();if(stored) notice('学习记录已合并。');
  } catch { notice('无法读取这份记录，请选择本站导出的学习记录文件。'); }
  event.target.value='';
});
document.addEventListener('keydown',event=>{
  if(overlay.hidden) return;
  if(event.key==='Escape') hideOverlay();
  if(event.key==='Tab') {
    const options=Array.from(overlay.querySelectorAll('button,textarea,[tabindex="0"]'));
    const first=options[0],last=options[options.length-1];
    if(event.shiftKey && document.activeElement===first){event.preventDefault();last.focus();}
    if(!event.shiftKey && document.activeElement===last){event.preventDefault();first.focus();}
  }
});
new MutationObserver(updateFormulaOverflow).observe(main, {childList:true, subtree:true});
main.addEventListener('toggle', updateFormulaOverflow, true);
window.addEventListener('resize', updateFormulaOverflow);
document.fonts?.addEventListener('loadingdone', updateFormulaOverflow);
window.addEventListener('hashchange',renderRoute);
renderRoute();
