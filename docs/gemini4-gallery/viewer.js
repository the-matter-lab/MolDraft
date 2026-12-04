'use strict';

const dialog = document.querySelector('#viewer');
const frame = document.querySelector('#mappa-frame');
const modelSelect = document.querySelector('#viewer-model');
const title = document.querySelector('#viewer-title');
let opener = null;

function showModel() {
  if (!opener) return;
  const name = opener.dataset.case;
  const model = modelSelect.value;
  frame.src = 'mappa/' + encodeURIComponent(name) + '/' + model + '.html?v=verdict-labels';
  dialog.querySelector(".open-full").href = frame.src;
  frame.title = opener.dataset.title + ' reference and ' +
    modelSelect.selectedOptions[0].textContent + ' structure';
}

document.querySelectorAll('.open-reference').forEach(button => {
  button.addEventListener('click', () => {
    opener = button;
    title.textContent = button.dataset.title;
    modelSelect.value = opener.dataset.model;
    dialog.showModal();
    showModel();
  });
});
modelSelect.addEventListener('change', showModel);
dialog.addEventListener('close', () => {
  frame.removeAttribute('src');
  opener?.focus();
  opener = null;
});
