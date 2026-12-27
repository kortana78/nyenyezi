# Scientific References and Data Attribution

## Survey data and archives

1. **Zwicky Transient Facility (ZTF)** — Bellm et al. 2019, *Publications of the
   Astronomical Society of the Pacific*, 131, 018002; Graham et al. 2019,
   *PASP*, 131, 078001.
2. **ZTF Science Data System (ZSDS) Explanatory Supplement**, v5.0, Masci et
   al., Caltech/IPAC — pixel bit-mask definitions (§10.3), image INFOBITS
   (§10.4), exposure timing (DR24 documentation §9).
   https://irsa.ipac.caltech.edu/data/ZTF/docs/ztf_pipelines_deliverables.pdf
3. **Caltech/IPAC Infrared Science Archive (IRSA)** ZTF API:
   https://irsa.ipac.caltech.edu/docs/program_interface/ztf_api.html
4. **NASA/JPL Small-Body Database (SBDB)** and **Horizons** system —
   Giorgini et al. 1996; https://ssd.jpl.nasa.gov/
5. **IAU Minor Planet Center (MPC)** — https://minorplanetcenter.net/
6. **Gaia DR3** — Gaia Collaboration et al. 2023, *A&A*, 674, A1 (future
   astrometric reference cross-check).
7. **Pan-STARRS1** — Chambers et al. 2016, *The Astrophysical Journal*, 154,
   (future cross-survey expansion).

## Algorithms and methods

8. Bertin & Arnouts 1996, *A&A Supplement Series*, 117, 393 (SExtractor;
   background estimation and source extraction implemented in SEP).
9. Bertin 2011, *Sources Extraction and Photometry in Astronomy* (SEP algorithm).
10. Calabretta & Greisen 2002, *A&A*, 395, 1077 (FITS WCS gnomonic projection).
11. Meeus 1998, *Astronomical Algorithms*, 2nd ed., ch. 4 (tangent-plane
    inverse).
12. Danby 1988, *Fundamentals of Celestial Mechanics*, 2nd ed. (Kepler solver
    initial guess).
13. Murray & Dermott 1999, *Solar System Dynamics* (Keplerian state propagation
    and orbital elements).
14. Bohlin et al. 2014, *AJ*, 147, 124 (HST/astrometric centroid precision scaling
    with SNR — applied as an order-of-magnitude model for ZTF centroid error).
15. Fischler & Bolles 1981, *Communications of the ACM*, 24, 381 (RANSAC).
16. Breiman 2001, *Machine Learning*, 45, 5 (Random Forest).
17. Astropy Collaboration et al. 2022, *ApJ*, 935, 167 (Astropy 5.0);
    Astropy 8.0 used here.
18. Astroquery — Ginsburg et al. 2019, *AJ*, 157, 98.

## Attribution

ZTF data are a joint project of Caltech and IPAC with funding from the National
Science Foundation (NSF), NASA and the California Institute of Technology.
JPL Horizons/SBDB are operated by NASA/JPL-Caltech. This research is independent
and is not affiliated with or endorsed by these institutions.
