// Emscripten 7.0.1 can emit the matrix library assignment before GLImmediate.
// Emit it after the library declarations so GLImmediate is initialized first.
addToLibrary({
  $GLImmediateSetup: {},
  $GLImmediateSetup__deps: ['$GLImmediate'],
  $GLImmediateSetup__postset: () => 'GLImmediate.matrixLib = ' + read('gl-matrix.js') + ';',
});
