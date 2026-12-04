# triangle-rs

A Rust library wrapped around the 2D mesh generator and Delaunay triangulator [Triangle](https://www.cs.cmu.edu/~quake/triangle.html)

## License

triangle-rs has two licenses:

- The Rust code and `src/wrapper.c` are under the [MIT license](LICENSE).
- Triangle's source files, `src/triangle.c` and `src/triangle.h`, are copyright Jonathan Richard Shewchuk and under [Triangle's own license](LICENSE-TRIANGLE). `src/triangle.c` is modified; the changes are listed at the top of the file.

**Triangle's license restricts commercial distribution.** Triangle may only be redistributed free of charge, and distributing it as part of a commercial system requires a direct arrangement with its author. Private, research and institutional use is free. Programs that use triangle-rs compile Triangle in, so distributing such a program means distributing Triangle under these terms.

The crate's SPDX license expression is `MIT AND LicenseRef-Triangle`.
