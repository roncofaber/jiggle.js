import terser from '@rollup/plugin-terser';

export default [
    {
        input: 'src/index.js',
        output: [
            { file: 'dist/jiggle.esm.js', format: 'esm' },
            { file: 'dist/jiggle.esm.min.js', format: 'esm', sourcemap: true, plugins: [terser()] },
        ],
    },
    {
        input: 'src/index.js',
        output: {
            file: 'dist/jiggle.umd.js',
            format: 'umd',
            intro: 'var JIGGLE_UMD = true;',
            name: 'Jiggle',
        },
    },
    {
        input: 'src/worker.js',
        output: {
            file: 'dist/jiggle.worker.js',
            format: 'esm',
        },
    },
];
