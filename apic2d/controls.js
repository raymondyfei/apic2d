// Included in APIC2D.js. Custom launchers without these controls still work.
(function () {
  if (typeof document === 'undefined') return;
  const scheme = document.getElementById('integrator');
  const order = document.getElementById('velocity-order');
  if (!scheme || !order) return;

  // Keep the scheme indices in INTEGRATOR_TYPE order and the order indices
  // in VELOCITY_ORDER order, starting with VO_DEFAULT (-1).
  for (const name of ['PIC', 'FLIP', 'RPIC', 'APIC', 'AFLIP', 'ASFLIP', 'IPIC']) {
    scheme.add(new Option(name, name.toLowerCase()));
  }
  for (const [key, label] of [['auto', 'Auto'], ['euler', 'Euler · 1st'], ['ra2', 'Ralston · 2nd'],
                              ['rk3', 'RK3 · 3rd'], ['rk4', 'RK4 · 4th']]) {
    order.add(new Option(label, key));
  }

  const params = new URLSearchParams(location.search);
  scheme.value = params.get('integrator') || 'apic';
  order.value = params.get('velocity-order') || 'auto';
  if (scheme.selectedIndex < 0) scheme.value = 'apic';
  if (order.selectedIndex < 0) order.value = 'auto';

  function updateDefault() {
    order.options[0].text = scheme.value === 'ipic' ? 'Auto (RK3)' : 'Auto (Euler)';
  }
  updateDefault();
  Module['arguments'] = ['--integrator=' + scheme.value];
  if (order.value !== 'auto') Module['arguments'].push('--velocity-order=' + order.value);

  // GLUT installs window-level capture handlers. Let native select controls
  // handle typing, arrows, and mouse releases without painting the water.
  for (const type of ['keydown', 'keyup', 'mousedown', 'mouseup', 'wheel']) {
    window.addEventListener(type, event => {
      if (event.target === scheme || event.target === order) event.stopImmediatePropagation();
    }, true);
  }
  const ready = Module['onRuntimeInitialized'];
  Module['onRuntimeInitialized'] = function () {
    if (ready) ready.call(Module);
    function apply() {
      updateDefault();
      Module['_apic2d_set_options'](scheme.selectedIndex, order.selectedIndex - 1);
    }
    for (const control of [scheme, order]) {
      control.addEventListener('change', apply);
      control.disabled = false;
    }
  };
})();
