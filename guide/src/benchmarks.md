# Benchmarks

This page compares the speed and memory of merkat with other tools that count k-mers. In all
charts, shorter bars are better. All tools count 31-mers.

[All results](all-results.md) has more measurements, and explains how each one was made.

## Human reads

The sample is NA12878, with 28.8 billion bases. Each tool used 8 threads on an Apple M5 and had
a memory limit of 4 GiB.

<div class="columns">
<div>

<table class="bars" style="--max: 317.3">
<caption>Time</caption>
<tr class="ours"><th scope="row">merkat</th><td><span style="--value: 35.4"></span>35.4 s</td></tr>
<tr><th scope="row">KMC 3</th><td><span style="--value: 161.8"></span>161.8 s</td></tr>
<tr><th scope="row">FastK</th><td><span style="--value: 317.3"></span>317.3 s</td></tr>
</table>

</div>
<div>

<table class="bars" style="--max: 5.9">
<caption>Peak memory</caption>
<tr class="ours"><th scope="row">merkat</th><td><span style="--value: 3.3"></span>3.3 GiB</td></tr>
<tr><th scope="row">KMC 3</th><td><span style="--value: 3.8"></span>3.8 GiB</td></tr>
<tr><th scope="row">FastK</th><td><span style="--value: 5.9"></span>5.9 GiB</td></tr>
</table>

</div>
</div>

## Worm reads

The sample is from the worm *C. elegans*, with 6.76 billion bases. The tools did not have the
4 GiB limit here.

On an Apple M5 with 8 threads:

<div class="columns">
<div>

<table class="bars" style="--max: 44.1">
<caption>Time</caption>
<tr class="ours"><th scope="row">merkat</th><td><span style="--value: 7.1"></span>7.1 s</td></tr>
<tr><th scope="row">KMC 3</th><td><span style="--value: 33.6"></span>33.6 s</td></tr>
<tr><th scope="row">FastK</th><td><span style="--value: 44.1"></span>44.1 s</td></tr>
</table>

</div>
<div>

<table class="bars" style="--max: 11.0">
<caption>Peak memory</caption>
<tr class="ours"><th scope="row">merkat</th><td><span style="--value: 5.7"></span>5.7 GiB</td></tr>
<tr><th scope="row">KMC 3</th><td><span style="--value: 11.0"></span>11.0 GiB</td></tr>
<tr><th scope="row">FastK</th><td><span style="--value: 9.9"></span>9.9 GiB</td></tr>
</table>

</div>
</div>

On an AMD EPYC server with 44 threads:

<div class="columns">
<div>

<table class="bars" style="--max: 22.5">
<caption>Time</caption>
<tr class="ours"><th scope="row">merkat</th><td><span style="--value: 5.1"></span>5.1 s</td></tr>
<tr><th scope="row">MKC</th><td><span style="--value: 14.3"></span>14.3 s</td></tr>
<tr><th scope="row">KMC 3</th><td><span style="--value: 22.5"></span>22.5 s</td></tr>
</table>

</div>
<div>

<table class="bars" style="--max: 11.2">
<caption>Peak memory</caption>
<tr class="ours"><th scope="row">merkat</th><td><span style="--value: 6.9"></span>6.9 GiB</td></tr>
<tr><th scope="row">MKC</th><td><span style="--value: 1.3"></span>1.3 GiB</td></tr>
<tr><th scope="row">KMC 3</th><td><span style="--value: 11.2"></span>11.2 GiB</td></tr>
</table>

</div>
</div>

MKC needs the least memory. With a limit of 4 GiB, merkat uses 2.6 GiB on this server and takes
4.5 s.

## A human CRAM file

The file has 33.6 billion bases. Each tool had a memory limit of 4 GiB on an Apple M5. KMC does
not read CRAM files, so its time includes converting the file with `samtools`.

<div class="columns">
<div>

<table class="bars" style="--max: 241.4">
<caption>Time</caption>
<tr class="ours"><th scope="row">merkat</th><td><span style="--value: 10.5"></span>10.5 s</td></tr>
<tr><th scope="row">FastK</th><td><span style="--value: 147.3"></span>147.3 s</td></tr>
<tr><th scope="row">KMC 3</th><td><span style="--value: 241.4"></span>241.4 s</td></tr>
</table>

</div>
<div>

<table class="bars" style="--max: 6.6">
<caption>Peak memory</caption>
<tr class="ours"><th scope="row">merkat</th><td><span style="--value: 2.4"></span>2.4 GiB</td></tr>
<tr><th scope="row">FastK</th><td><span style="--value: 6.6"></span>6.6 GiB</td></tr>
<tr><th scope="row">KMC 3</th><td><span style="--value: 3.8"></span>3.8 GiB</td></tr>
</table>

</div>
</div>

## Other tasks

These are the times of merkat and KMC 3 on an Apple M5:

| Task | merkat | KMC 3 |
|---|---:|---:|
| [Look up](databases.md) one k-mer | 108 ns | 247 ns |
| [Filter](filter.md) 10 million reads | 6.4 s | 20.5 s |
| [Combine](combine.md) two databases with `a + b` | 1.53 s | 6.47 s |
| [Convert](other-tools.md) a KMC database to KFF | 0.70 s | 2.03 s |
