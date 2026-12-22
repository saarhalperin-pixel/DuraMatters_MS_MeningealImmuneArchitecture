/* Image-only Dura Matters gallery. No external services or tracking. */
(() => {
  'use strict';
  const photos = JSON.parse(document.getElementById('atlas-data').textContent);
  const dialog = document.querySelector('.photo-viewer');
  const stage = dialog.querySelector('.photo-viewer__stage');
  const frame = dialog.querySelector('.photo-viewer__image');
  const image = document.getElementById('photo-image');
  const zoomButton = document.getElementById('zoom');
  const detailButton = document.getElementById('detail');
  const inset = dialog.querySelector('.detail-inset');
  const detailImage = document.getElementById('detail-image');
  const sharpenButton = document.getElementById('sharpen-detail');
  let sharpened = true, detailX = 50, detailY = 50;
  const thumbnails = dialog.querySelector('.viewer-thumbnails');
  let selected = null, opener = null, zoomed = false, detail = false, touchX = null;
  const zoomLabel = () => 'Zoom in';
  const groupPhotos = () => photos.filter(p => p.group === selected?.group);
  function positionDetail(x = detailX, y = detailY) {
    detailX = x; detailY = y;
    if (!detail) return;
    const box = image.getBoundingClientRect(), viewport = detailImage.parentElement;
    const width = box.width * 2.5, height = box.height * 2.5;
    const offset = (size, view, percent) => size < view ? (view - size) / 2
      : Math.min(0, Math.max(view - size, view / 2 - size * percent / 100));
    detailImage.style.cssText = `width:${width}px;height:${height}px;left:${offset(width, viewport.clientWidth, x)}px;top:${offset(height, viewport.clientHeight, y)}px;transform:none;filter:${sharpened ? "url(#atlas-detail-sharpen)" : "none"};`;
  }
  function pointDetail(event) {
    if (!detail) return;
    const box = image.getBoundingClientRect();
    positionDetail(Math.max(0, Math.min(100, 100 * (event.clientX - box.left) / box.width)),
      Math.max(0, Math.min(100, 100 * (event.clientY - box.top) / box.height)));
  }
  image.addEventListener('pointermove', event => { if (event.buttons === 0) pointDetail(event); });
  image.addEventListener('load', () => positionDetail());
  new ResizeObserver(() => positionDetail()).observe(image);
  function resetTools() {
    zoomed = false; detail = false; detailX = 50; detailY = 50;
    frame.classList.remove('is-zoomed', 'is-selecting');
    frame.scrollTo(0, 0); inset.hidden = true;
    image.style.width = '';
    frame.classList.remove('is-panning');
    zoomButton.textContent = zoomLabel(); zoomButton.setAttribute('aria-pressed', 'false');
    detailButton.setAttribute('aria-pressed', 'false');
  }
  function choose(photo) {
    selected = photo; resetTools();
    detailButton.hidden = Boolean(photo.native); sharpenButton.hidden = Boolean(photo.native);
    sharpenButton.setAttribute('aria-pressed', String(sharpened));
    history.replaceState(null, '', `#${photo.id}`);
    const items = groupPhotos(), index = items.findIndex(p => p.id === photo.id);
    dialog.dataset.single = String(items.length === 1);
    document.getElementById('photo-position').textContent = `${index + 1} / ${items.length}`;
    document.getElementById('photo-title').textContent = photo.title;
    document.getElementById('photo-caption').textContent = photo.caption;
    image.src = photo.src; image.alt = photo.caption;
    image.width = photo.width; image.height = photo.height;
    detailImage.src = photo.src;
    dialog.setAttribute('aria-label', `Photograph: ${photo.title}`);
    thumbnails.replaceChildren(...items.map(p => {
      const button = document.createElement('button'); button.type = 'button';
      button.setAttribute('aria-label', `View ${p.id}: ${p.title}`);
      if (p.id === photo.id) button.setAttribute('aria-current', 'true');
      const img = document.createElement('img'); img.src = p.thumbnail; img.alt = ''; img.loading = 'lazy';
      const span = document.createElement('span'); span.textContent = p.shortLabel || 'Overview';
      button.append(img, span); button.addEventListener('click', () => choose(p)); return button;
    }));
    thumbnails.querySelector('[aria-current="true"]')?.scrollIntoView({ block: 'nearest', inline: 'nearest' });
  }
  function open(photo, element) {
    opener = element; choose(photo); dialog.showModal(); document.body.classList.add('gallery-open');
    document.getElementById('close').focus();
    history.replaceState(null, '', `#${photo.id}`);
  }
  function close() { dialog.close(); }
  function move(direction) {
    const items = groupPhotos();
    if (items.length < 2) return;
    const i = items.findIndex(p => p.id === selected.id);
    choose(items[(i + direction + items.length) % items.length]);
    history.replaceState(null, '', `#${selected.id}`);
  }
  document.querySelectorAll('[data-photo]').forEach(button => {
    button.addEventListener('click', () => open(photos.find(p => p.id === button.dataset.photo), button));
  });
  document.getElementById('close').addEventListener('click', close);
  dialog.addEventListener('close', () => {
    document.body.classList.remove('gallery-open');
    if (selected) history.replaceState(null, '', `#${selected.group}`);
    resetTools(); selected = null; opener?.focus();
  });
  dialog.querySelector('.viewer-previous').addEventListener('click', () => move(-1));
  dialog.querySelector('.viewer-next').addEventListener('click', () => move(1));
  dialog.addEventListener('keydown', event => {
    if (event.key === 'ArrowRight') { event.preventDefault(); move(1); }
    if (event.key === 'ArrowLeft') { event.preventDefault(); move(-1); }
  });
  zoomButton.addEventListener('click', () => {
    zoomed = !zoomed; frame.classList.toggle('is-zoomed', zoomed); frame.scrollTo(0, 0);
    image.style.width = zoomed && selected.native ? `${selected.width}px` : '';
    zoomButton.textContent = zoomed ? 'Fit image' : zoomLabel();
    zoomButton.setAttribute('aria-pressed', String(zoomed));
  });
  detailButton.addEventListener('click', () => {
    detail = !detail; inset.hidden = !detail; frame.classList.toggle('is-selecting', detail);
    detailButton.setAttribute('aria-pressed', String(detail)); positionDetail();
  });
  sharpenButton.addEventListener('click', () => {
    sharpened = !sharpened; sharpenButton.setAttribute('aria-pressed', String(sharpened)); positionDetail();
  });
  document.getElementById('close-detail').addEventListener('click', () => {
    detail = false; inset.hidden = true; frame.classList.remove('is-selecting');
    detailButton.setAttribute('aria-pressed', 'false');
  });
  image.addEventListener('click', event => {
    if (!detail) return; const box = image.getBoundingClientRect();
    positionDetail(Math.max(0, Math.min(100, 100 * (event.clientX - box.left) / box.width)),
      Math.max(0, Math.min(100, 100 * (event.clientY - box.top) / box.height)));
  });
  stage.addEventListener('touchstart', e => { touchX = e.touches[0]?.clientX ?? null; }, { passive: true });
  stage.addEventListener('touchend', e => {
    if (!zoomed && !detail && touchX !== null) {
      const dx = (e.changedTouches[0]?.clientX ?? touchX) - touchX;
      if (Math.abs(dx) > 70) move(dx < 0 ? 1 : -1);
    } touchX = null;
  }, { passive: true });
  // Pan an enlarged image without moving or changing the underlying pixels.
  let pan = null, suppressPanClick = false;
  image.draggable = false;
  frame.addEventListener('pointerdown', event => {
    if (!zoomed || !event.isPrimary || event.button !== 0) return;
    suppressPanClick = false;
    pan = { id: event.pointerId, x: event.clientX, y: event.clientY,
      left: frame.scrollLeft, top: frame.scrollTop, moved: false };
    frame.setPointerCapture(event.pointerId);
    frame.classList.add('is-panning');
  });
  frame.addEventListener('pointermove', event => {
    if (!pan || event.pointerId !== pan.id) return;
    const dx = event.clientX - pan.x, dy = event.clientY - pan.y;
    if (Math.hypot(dx, dy) > 3) pan.moved = true;
    if (pan.moved) {
      event.preventDefault();
      frame.scrollLeft = pan.left - dx;
      frame.scrollTop = pan.top - dy;
    }
  });
  function finishPan(event) {
    if (!pan || event.pointerId !== pan.id) return;
    suppressPanClick = pan.moved;
    if (!pan.moved) pointDetail(event);
    pan = null;
    frame.classList.remove('is-panning');
    if (frame.hasPointerCapture(event.pointerId)) frame.releasePointerCapture(event.pointerId);
  }
  frame.addEventListener('pointerup', finishPan);
  frame.addEventListener('pointercancel', finishPan);
  frame.addEventListener('lostpointercapture', finishPan);
  frame.addEventListener('click', event => {
    if (suppressPanClick) { event.preventDefault(); event.stopImmediatePropagation(); suppressPanClick = false; }
  }, true);
  const initial = photos.find(p => '#' + p.id === location.hash);
  if (initial) open(initial, null);
})();

/* Shared page navigation for the collection and microscopy galleries. */
(() => {
  const button = document.createElement('button');
  button.type = 'button';
  button.className = 'back-to-top';
  button.hidden = true;
  button.setAttribute('aria-label', 'Back to top');
  button.innerHTML = '<span aria-hidden="true">↑</span><span>Back to top</span>';
  document.body.append(button);
  const update = () => { button.hidden = window.scrollY < 600; };
  window.addEventListener('scroll', update, { passive: true });
  window.addEventListener('pageshow', update);
  button.addEventListener('click', () => {
    const heading = document.querySelector('h1');
    if (heading) {
      heading.setAttribute('tabindex', '-1');
      heading.focus({ preventScroll: true });
    }
    history.replaceState(null, '', location.pathname + location.search);
    window.scrollTo({ top: 0, behavior: window.matchMedia('(prefers-reduced-motion: reduce)').matches ? 'instant' : 'smooth' });
  });
  update();
})();
