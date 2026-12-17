use criterion::{criterion_group, criterion_main, BenchmarkId, Criterion};
use streaming_hull_experiments::{hull::{Measure, StreamingHull}, generators::random_disk};

fn bench_insert(c: &mut Criterion) {
    let mut group = c.benchmark_group("hull_insert_k50");
    for &n in &[1_000usize, 5_000, 20_000, 100_000] {
        let pts = random_disk(n, 42);
        group.bench_with_input(BenchmarkId::from_parameter(n), &pts, |b, pts| {
            b.iter(|| {
                let mut sh = StreamingHull::new(50, Measure::Area);
                for &p in pts { sh.insert(p); }
                sh.n_hull()
            });
        });
    }
    group.finish();
}

criterion_group!(benches, bench_insert);
criterion_main!(benches);
