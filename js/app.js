/**
 * Main application controller — lesson navigation and lifecycle.
 */
(function () {
    const lessons = {
        intro: LessonIntro,
        delaunay: LessonDelaunay,
        cdt: LessonCDT,
        sizefield: LessonSizeField,
        refinement: LessonRefinement,
        pipeline: LessonPipeline,
    };

    let activeLesson = null;
    let initialized = {};

    function switchLesson(name) {
        // Stop current lesson
        if (activeLesson && lessons[activeLesson]) {
            lessons[activeLesson].stop();
        }

        // Update DOM
        document.querySelectorAll('.lesson').forEach(el => el.classList.remove('active'));
        document.querySelectorAll('#lesson-nav li').forEach(el => el.classList.remove('active'));

        const section = document.getElementById('lesson-' + name);
        if (section) section.classList.add('active');

        const navItem = document.querySelector(`#lesson-nav li[data-lesson="${name}"]`);
        if (navItem) navItem.classList.add('active');

        // Initialize lesson if first time
        if (!initialized[name] && lessons[name]) {
            lessons[name].init();
            initialized[name] = true;
        }

        // Start new lesson
        if (lessons[name]) {
            lessons[name].start();
        }

        activeLesson = name;
    }

    // Nav click handlers
    document.querySelectorAll('#lesson-nav li').forEach(li => {
        li.addEventListener('click', () => {
            const lesson = li.dataset.lesson;
            if (lesson) switchLesson(lesson);
        });
    });

    // Next/Prev button handlers
    document.querySelectorAll('.next-lesson, .prev-lesson').forEach(btn => {
        btn.addEventListener('click', () => {
            const target = btn.dataset.target;
            if (target) switchLesson(target);
        });
    });

    // Start with intro lesson
    switchLesson('intro');
})();
