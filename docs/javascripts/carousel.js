(function () {
  function initCarousel(root) {
    if (root.dataset.carouselReady === "true") return;
    root.dataset.carouselReady = "true";

    var slides = Array.prototype.slice.call(
      root.querySelectorAll(".letz-carousel__slide")
    );
    var dots = Array.prototype.slice.call(
      root.querySelectorAll(".letz-carousel__dot")
    );
    var prevBtn = root.querySelector(".letz-carousel__btn--prev");
    var nextBtn = root.querySelector(".letz-carousel__btn--next");
    if (slides.length <= 1) return;

    var index = slides.findIndex(function (s) {
      return s.classList.contains("is-active");
    });
    if (index < 0) index = 0;

    var timer = null;
    var intervalMs = parseInt(root.dataset.interval || "3000", 10);
    var reduceMotion =
      window.matchMedia &&
      window.matchMedia("(prefers-reduced-motion: reduce)").matches;

    function show(nextIndex) {
      index = (nextIndex + slides.length) % slides.length;
      slides.forEach(function (slide, i) {
        var active = i === index;
        slide.classList.toggle("is-active", active);
        slide.setAttribute("aria-hidden", active ? "false" : "true");
      });
      dots.forEach(function (dot, i) {
        var active = i === index;
        dot.classList.toggle("is-active", active);
        dot.setAttribute("aria-selected", active ? "true" : "false");
      });
    }

    function stopAuto() {
      if (timer !== null) {
        window.clearInterval(timer);
        timer = null;
      }
    }

    function startAuto() {
      if (reduceMotion || intervalMs <= 0) return;
      stopAuto();
      timer = window.setInterval(function () {
        show(index + 1);
      }, intervalMs);
    }

    if (prevBtn) {
      prevBtn.addEventListener("click", function () {
        show(index - 1);
        startAuto();
      });
    }

    if (nextBtn) {
      nextBtn.addEventListener("click", function () {
        show(index + 1);
        startAuto();
      });
    }

    dots.forEach(function (dot, i) {
      dot.addEventListener("click", function () {
        show(i);
        startAuto();
      });
    });

    root.addEventListener("keydown", function (e) {
      if (e.key === "ArrowLeft") {
        e.preventDefault();
        show(index - 1);
        startAuto();
      } else if (e.key === "ArrowRight") {
        e.preventDefault();
        show(index + 1);
        startAuto();
      }
    });

    root.addEventListener("mouseenter", stopAuto);
    root.addEventListener("mouseleave", startAuto);

    show(index);
    startAuto();
  }

  function initAll() {
    document.querySelectorAll(".letz-carousel").forEach(initCarousel);
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", initAll);
  } else {
    initAll();
  }
})();
