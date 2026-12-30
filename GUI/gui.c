#include <gtk/gtk.h>
#include <signal.h>
#include <string.h>
#include <sys/wait.h>

typedef struct {
  const char *key;
  const char *label;
  GtkWidget *entry;
} ParamField;

typedef struct {
  GtkWidget *window;
  GtkWidget *entry_project;
  GtkWidget *entry_run_dir;
  GtkWidget *entry_bin;
  GtkWidget *spin_nproc;
  GtkWidget *combo_mode;
  GtkWidget *text_input;
  GtkWidget *text_log;
  GtkWidget *status_label;
  GtkWidget *btn_run;
  GtkWidget *btn_stop;
  GtkWidget *entry_plot_cmd;

  ParamField fields[19];
  int nfields;

  GPid child_pid;
  GIOChannel *stdout_ch;
  GIOChannel *stderr_ch;
  guint stdout_watch_id;
  guint stderr_watch_id;
  gboolean running;
} App;

typedef struct {
  GtkWidget *entry;
  GtkWidget *window;
  gboolean select_folder;
} PathPickerData;

typedef struct {
  gchar *path;
  guint64 mtime;
  guint32 usec;
  goffset size;
} PlotFile;

static const int k_mode_values[] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10};

static const char *k_app_css =
    "window { background-color: #f2f5f9; color: #1e293b; }\n"
    "headerbar {\n"
    "  background-image: none;\n"
    "  background-color: #0f172a;\n"
    "  border-bottom: 1px solid #020617;\n"
    "  box-shadow: none;\n"
    "  min-height: 48px;\n"
    "  padding: 0 12px;\n"
    "}\n"
    "headerbar .title { color: #f8fafc; font-weight: 700; font-size: 15px; }\n"
    "headerbar .subtitle { color: #94a3b8; font-size: 11px; }\n"
    "headerbar button {\n"
    "  background-color: transparent;\n"
    "  border-color: transparent;\n"
    "  color: #e2e8f0;\n"
    "}\n"
    "headerbar button:hover { background-color: #1e293b; border-color: #334155; }\n"
    ".card {\n"
    "  background-color: #ffffff;\n"
    "  border: 1px solid #d7e0ec;\n"
    "  border-radius: 10px;\n"
    "  padding: 12px;\n"
    "  box-shadow: 0 1px 2px rgba(15, 23, 42, 0.05);\n"
    "}\n"
    ".card-title {\n"
    "  color: #334155;\n"
    "  font-size: 13px;\n"
    "  font-weight: 700;\n"
    "}\n"
    ".field-label {\n"
    "  color: #475569;\n"
    "  font-size: 12px;\n"
    "  font-weight: 600;\n"
    "}\n"
    ".tile-label {\n"
    "  color: #64748b;\n"
    "  font-size: 11px;\n"
    "  font-weight: 600;\n"
    "}\n"
    ".section-label {\n"
    "  color: #64748b;\n"
    "  font-size: 11px;\n"
    "  font-weight: 700;\n"
    "}\n"
    "entry, spinbutton {\n"
    "  min-height: 28px;\n"
    "  padding: 2px 8px;\n"
    "  border: 1px solid #cbd5e1;\n"
    "  border-radius: 6px;\n"
    "  background-color: #ffffff;\n"
    "  background-image: none;\n"
    "  color: #0f172a;\n"
    "  box-shadow: none;\n"
    "}\n"
    "entry:focus, spinbutton:focus {\n"
    "  border-color: #2563eb;\n"
    "  box-shadow: 0 0 0 2px rgba(37, 99, 235, 0.16);\n"
    "}\n"
    "entry selection { background-color: #bfdbfe; color: #0f172a; }\n"
    "combobox button {\n"
    "  min-height: 28px;\n"
    "  padding: 2px 10px;\n"
    "  border: 1px solid #cbd5e1;\n"
    "  border-radius: 6px;\n"
    "  background-image: none;\n"
    "  background-color: #ffffff;\n"
    "  color: #0f172a;\n"
    "  box-shadow: none;\n"
    "}\n"
    "combobox button:hover { border-color: #94a3b8; background-color: #f8fafc; }\n"
    "button {\n"
    "  min-height: 28px;\n"
    "  padding: 4px 12px;\n"
    "  border: 1px solid #cbd5e1;\n"
    "  border-radius: 6px;\n"
    "  background-image: none;\n"
    "  background-color: #f8fafc;\n"
    "  color: #334155;\n"
    "  font-weight: 600;\n"
    "  box-shadow: none;\n"
    "}\n"
    "button:hover {\n"
    "  border-color: #94a3b8;\n"
    "  background-color: #eef2f7;\n"
    "}\n"
    "button:active { background-color: #e2e8f0; }\n"
    "button.small {\n"
    "  min-height: 26px;\n"
    "  padding: 2px 9px;\n"
    "  font-size: 12px;\n"
    "}\n"
    "button.primary {\n"
    "  background-color: #2563eb;\n"
    "  border-color: #2563eb;\n"
    "  color: #ffffff;\n"
    "}\n"
    "button.primary:hover {\n"
    "  background-color: #1d4ed8;\n"
    "  border-color: #1d4ed8;\n"
    "}\n"
    "button.danger {\n"
    "  background-color: #dc2626;\n"
    "  border-color: #dc2626;\n"
    "  color: #ffffff;\n"
    "}\n"
    "button.danger:hover {\n"
    "  background-color: #b91c1c;\n"
    "  border-color: #b91c1c;\n"
    "}\n"
    "button.accent {\n"
    "  background-color: #eff6ff;\n"
    "  border-color: #93c5fd;\n"
    "  color: #1d4ed8;\n"
    "}\n"
    "button.accent:hover { background-color: #dbeafe; border-color: #60a5fa; }\n"
    "button.ghost {\n"
    "  min-height: 24px;\n"
    "  padding: 2px 9px;\n"
    "  background-color: #1e293b;\n"
    "  border-color: #334155;\n"
    "  color: #cbd5e1;\n"
    "  font-size: 11px;\n"
    "}\n"
    "button.ghost:hover { background-color: #334155; border-color: #475569; color: #f8fafc; }\n"
    "button:disabled {\n"
    "  background-color: #e2e8f0;\n"
    "  border-color: #e2e8f0;\n"
    "  color: #94a3b8;\n"
    "}\n"
    "scrolledwindow.editor-scroll {\n"
    "  border: 1px solid #cbd5e1;\n"
    "  border-radius: 8px;\n"
    "  background-color: #ffffff;\n"
    "}\n"
    "textview, textview text {\n"
    "  background-color: #ffffff;\n"
    "  color: #0f172a;\n"
    "  font-family: \"DejaVu Sans Mono\", Monospace;\n"
    "  font-size: 12px;\n"
    "}\n"
    ".console-card {\n"
    "  background-color: #0f172a;\n"
    "  border-color: #1e293b;\n"
    "}\n"
    ".console-card .card-title { color: #e2e8f0; }\n"
    "scrolledwindow.console-scroll {\n"
    "  border: 1px solid #1e293b;\n"
    "  border-radius: 8px;\n"
    "  background-color: #020617;\n"
    "}\n"
    ".console-text, .console-text text {\n"
    "  background-color: #020617;\n"
    "  color: #dbeafe;\n"
    "  font-family: \"DejaVu Sans Mono\", Monospace;\n"
    "  font-size: 12px;\n"
    "}\n"
    "scrollbar slider {\n"
    "  min-width: 8px;\n"
    "  min-height: 8px;\n"
    "  border-radius: 4px;\n"
    "  background-color: #94a3b8;\n"
    "}\n"
    "scrollbar slider:hover { background-color: #64748b; }\n"
    ".statusbar {\n"
    "  background-color: #e8eef6;\n"
    "  border-top: 1px solid #d1dbe8;\n"
    "  padding: 7px 16px;\n"
    "}\n"
    ".status-label { font-size: 12px; font-weight: 600; }\n"
    ".status-idle { color: #475569; }\n"
    ".status-running { color: #2563eb; }\n"
    ".status-success { color: #15803d; }\n"
    ".status-error { color: #dc2626; }\n"
    ".status-hint { color: #64748b; font-size: 11px; }\n";

static void add_class(GtkWidget *widget, const char *name) {
  gtk_style_context_add_class(gtk_widget_get_style_context(widget), name);
}

static void apply_theme(void) {
  GtkCssProvider *provider = gtk_css_provider_new();
  gtk_css_provider_load_from_data(provider, k_app_css, -1, NULL);
  gtk_style_context_add_provider_for_screen(
      gdk_screen_get_default(), GTK_STYLE_PROVIDER(provider),
      GTK_STYLE_PROVIDER_PRIORITY_APPLICATION);
  g_object_unref(provider);
}

static void append_log(App *app, const char *text) {
  GtkTextBuffer *buf = gtk_text_view_get_buffer(GTK_TEXT_VIEW(app->text_log));
  GtkTextIter end;
  gtk_text_buffer_get_end_iter(buf, &end);
  gtk_text_buffer_insert(buf, &end, text, -1);
  gtk_text_buffer_get_end_iter(buf, &end);
  gtk_text_view_scroll_to_iter(GTK_TEXT_VIEW(app->text_log), &end, 0.0, FALSE, 0.0, 0.0);
}

static void set_status(App *app, const char *msg) {
  GtkStyleContext *ctx = gtk_widget_get_style_context(app->status_label);
  const char *state = "status-idle";

  if (strstr(msg, "Running") || strstr(msg, "Stopping")) {
    state = "status-running";
  } else if (strstr(msg, "Failed") || strstr(msg, "failed") ||
             strstr(msg, "Invalid") || strstr(msg, "invalid")) {
    state = "status-error";
  } else if (strstr(msg, "Loaded") || strstr(msg, "Saved") ||
             strstr(msg, "Updated") || strstr(msg, "Applied") ||
             strstr(msg, "finished") || strstr(msg, "completed")) {
    state = "status-success";
  }

  gtk_style_context_remove_class(ctx, "status-idle");
  gtk_style_context_remove_class(ctx, "status-running");
  gtk_style_context_remove_class(ctx, "status-success");
  gtk_style_context_remove_class(ctx, "status-error");
  if (strcmp(msg, "Idle") == 0) state = "status-idle";
  add_class(app->status_label, state);
  gtk_label_set_text(GTK_LABEL(app->status_label), msg);
}

static gchar *get_text_from_view(GtkWidget *text_view) {
  GtkTextBuffer *buf = gtk_text_view_get_buffer(GTK_TEXT_VIEW(text_view));
  GtkTextIter start, end;
  gtk_text_buffer_get_start_iter(buf, &start);
  gtk_text_buffer_get_end_iter(buf, &end);
  return gtk_text_buffer_get_text(buf, &start, &end, FALSE);
}

static void set_text_to_view(GtkWidget *text_view, const gchar *text) {
  GtkTextBuffer *buf = gtk_text_view_get_buffer(GTK_TEXT_VIEW(text_view));
  gtk_text_buffer_set_text(buf, text ? text : "", -1);
}

static int selected_mode_value(App *app) {
  int idx = gtk_combo_box_get_active(GTK_COMBO_BOX(app->combo_mode));
  if (idx < 0 || idx >= (int)(sizeof(k_mode_values) / sizeof(k_mode_values[0]))) return 0;
  return k_mode_values[idx];
}

static void set_mode_combo(App *app, int mode) {
  for (int i = 0; i < (int)(sizeof(k_mode_values) / sizeof(k_mode_values[0])); i++) {
    if (k_mode_values[i] == mode) {
      gtk_combo_box_set_active(GTK_COMBO_BOX(app->combo_mode), i);
      return;
    }
  }
}

static gchar *upsert_param_line(const gchar *content, const gchar *key, const gchar *value) {
  GString *out = g_string_new("");
  gboolean found = FALSE;
  gchar **lines = g_strsplit(content ? content : "", "\n", -1);

  for (int i = 0; lines[i] != NULL; i++) {
    gchar *trim = g_strdup(lines[i]);
    g_strstrip(trim);
    if (g_str_has_prefix(trim, key)) {
      const gchar *p = trim + strlen(key);
      if (*p == '=' || g_str_has_prefix(p, " =")) {
        g_string_append_printf(out, "%s=%s\n", key, value);
        found = TRUE;
      } else {
        g_string_append(out, lines[i]);
        g_string_append_c(out, '\n');
      }
    } else {
      g_string_append(out, lines[i]);
      g_string_append_c(out, '\n');
    }
    g_free(trim);
  }

  if (!found) g_string_append_printf(out, "%s=%s\n", key, value);
  g_strfreev(lines);
  return g_string_free(out, FALSE);
}

static gchar *extract_param_value(const gchar *content, const gchar *key) {
  gchar **lines = g_strsplit(content ? content : "", "\n", -1);
  gchar *result = NULL;

  for (int i = 0; lines[i] != NULL; i++) {
    gchar *line = g_strdup(lines[i]);
    gchar *trim = g_strstrip(line);
    if (!g_str_has_prefix(trim, key)) {
      g_free(line);
      continue;
    }

    gchar *p = trim + strlen(key);
    while (*p == ' ' || *p == '\t') p++;
    if (*p != '=') {
      g_free(line);
      continue;
    }
    p++;
    while (*p == ' ' || *p == '\t') p++;
    gchar *comment = strstr(p, "//");
    if (comment) *comment = '\0';
    g_strstrip(p);
    result = g_strdup(p);
    g_free(line);
    break;
  }

  g_strfreev(lines);
  return result;
}

static gchar *build_inputpar_path(App *app) {
  const gchar *run_dir = gtk_entry_get_text(GTK_ENTRY(app->entry_run_dir));
  return g_build_filename(run_dir, "inputpar.txt", NULL);
}

static void sync_form_from_text(App *app) {
  gchar *content = get_text_from_view(app->text_input);
  for (int i = 0; i < app->nfields; i++) {
    gchar *v = extract_param_value(content, app->fields[i].key);
    if (v) {
      gtk_entry_set_text(GTK_ENTRY(app->fields[i].entry), v);
    } else if (g_strcmp0(app->fields[i].key, "eachopt") == 0) {
      gtk_entry_set_text(GTK_ENTRY(app->fields[i].entry), "0");
    } else {
      gtk_entry_set_text(GTK_ENTRY(app->fields[i].entry), "");
    }
    g_free(v);
  }
  gchar *mode = extract_param_value(content, "mode");
  if (mode && *mode) set_mode_combo(app, atoi(mode));
  g_free(mode);
  g_free(content);
}

static void sync_text_from_form(App *app) {
  gchar *content = get_text_from_view(app->text_input);
  gchar *next = content;

  for (int i = 0; i < app->nfields; i++) {
    const gchar *val = gtk_entry_get_text(GTK_ENTRY(app->fields[i].entry));
    if (!val || !*val) continue;
    gchar *patched = upsert_param_line(next, app->fields[i].key, val);
    g_free(next);
    next = patched;
  }

  gchar mode_str[32];
  g_snprintf(mode_str, sizeof(mode_str), "%d", selected_mode_value(app));
  gchar *patched_mode = upsert_param_line(next, "mode", mode_str);
  g_free(next);
  set_text_to_view(app->text_input, patched_mode);
  g_free(patched_mode);
}

static gboolean save_inputpar(App *app, GError **err) {
  sync_text_from_form(app);
  gchar *path = build_inputpar_path(app);
  gchar *content = get_text_from_view(app->text_input);
  gboolean ok = g_file_set_contents(path, content, -1, err);
  g_free(path);
  g_free(content);
  return ok;
}

static gboolean is_plot_file_name(const gchar *name) {
  static const char *extensions[] = {
      ".pdf", ".png", ".jpg", ".jpeg", ".svg", ".gif", ".webp", ".eps", ".ps", NULL};
  gchar *lower = g_ascii_strdown(name, -1);
  gboolean match = FALSE;

  for (int i = 0; extensions[i]; i++) {
    if (g_str_has_suffix(lower, extensions[i])) {
      match = TRUE;
      break;
    }
  }
  g_free(lower);
  return match;
}

static void free_plot_file(gpointer data) {
  PlotFile *file = (PlotFile *)data;
  if (!file) return;
  g_free(file->path);
  g_free(file);
}

static PlotFile *read_plot_file_info(const gchar *path) {
  GFile *file = g_file_new_for_path(path);
  GFileInfo *info = g_file_query_info(
      file,
      G_FILE_ATTRIBUTE_TIME_MODIFIED "," G_FILE_ATTRIBUTE_TIME_MODIFIED_USEC
      "," G_FILE_ATTRIBUTE_STANDARD_SIZE,
      G_FILE_QUERY_INFO_NONE, NULL, NULL);
  if (!info) {
    g_object_unref(file);
    return NULL;
  }

  PlotFile *result = g_new0(PlotFile, 1);
  result->path = g_strdup(path);
  result->mtime = g_file_info_get_attribute_uint64(info, G_FILE_ATTRIBUTE_TIME_MODIFIED);
  result->usec = g_file_info_get_attribute_uint32(info, G_FILE_ATTRIBUTE_TIME_MODIFIED_USEC);
  result->size = g_file_info_get_size(info);
  g_object_unref(info);
  g_object_unref(file);
  return result;
}

static gint compare_plot_file_path(gconstpointer a, gconstpointer b) {
  const PlotFile *pa = *(PlotFile * const *)a;
  const PlotFile *pb = *(PlotFile * const *)b;
  return g_strcmp0(pa->path, pb->path);
}

static GPtrArray *collect_plot_files(const gchar *run_dir) {
  GPtrArray *files = g_ptr_array_new_with_free_func(free_plot_file);
  GDir *dir = g_dir_open(run_dir, 0, NULL);
  if (!dir) return files;

  const gchar *name;
  while ((name = g_dir_read_name(dir)) != NULL) {
    if (name[0] == '.' || !is_plot_file_name(name)) continue;
    gchar *path = g_build_filename(run_dir, name, NULL);
    PlotFile *plot = read_plot_file_info(path);
    g_free(path);
    if (plot) g_ptr_array_add(files, plot);
  }
  g_dir_close(dir);
  g_ptr_array_sort(files, compare_plot_file_path);
  return files;
}

static PlotFile *find_plot_file(GPtrArray *files, const gchar *path) {
  for (guint i = 0; i < files->len; i++) {
    PlotFile *file = g_ptr_array_index(files, i);
    if (g_strcmp0(file->path, path) == 0) return file;
  }
  return NULL;
}

static gboolean plot_file_changed(const PlotFile *now, const PlotFile *before) {
  if (!before) return TRUE;
  return now->mtime != before->mtime || now->usec != before->usec ||
         now->size != before->size;
}

static PlotFile *latest_plot_file(GPtrArray *files) {
  PlotFile *latest = NULL;
  for (guint i = 0; i < files->len; i++) {
    PlotFile *file = g_ptr_array_index(files, i);
    if (!latest || file->mtime > latest->mtime ||
        (file->mtime == latest->mtime && file->usec > latest->usec)) {
      latest = file;
    }
  }
  return latest;
}

static gboolean launch_plot_viewer(App *app, const gchar *run_dir, const gchar *path) {
  GError *err = NULL;
  gboolean ok = FALSE;
  gchar *opener = g_find_program_in_path("xdg-open");

  if (opener) {
    gchar *argv[] = {opener, (gchar *)path, NULL};
    ok = g_spawn_async(run_dir, argv, NULL,
                       G_SPAWN_STDOUT_TO_DEV_NULL | G_SPAWN_STDERR_TO_DEV_NULL,
                       NULL, NULL, NULL, &err);
    g_free(opener);
  }

  if (!ok) {
    if (err) g_clear_error(&err);
    gchar *gio = g_find_program_in_path("gio");
    if (gio) {
      gchar *argv[] = {gio, (gchar *)"open", (gchar *)path, NULL};
      ok = g_spawn_async(run_dir, argv, NULL,
                         G_SPAWN_STDOUT_TO_DEV_NULL | G_SPAWN_STDERR_TO_DEV_NULL,
                         NULL, NULL, NULL, &err);
      g_free(gio);
    }
  }

  if (!ok) {
    gchar *msg = g_strdup_printf("[GUI] Failed to open plot viewer: %s\n",
                                 err ? err->message : "no opener found");
    append_log(app, msg);
    g_free(msg);
    if (err) g_error_free(err);
    return FALSE;
  }
  return TRUE;
}

static void open_updated_plots(App *app, const gchar *run_dir, GPtrArray *before) {
  GPtrArray *after = collect_plot_files(run_dir);
  guint changed = 0;

  for (guint i = 0; i < after->len; i++) {
    PlotFile *file = g_ptr_array_index(after, i);
    PlotFile *prev = find_plot_file(before, file->path);
    if (!plot_file_changed(file, prev)) continue;

    changed++;
    gchar *msg = g_strdup_printf("[GUI] Opening plot: %s\n", file->path);
    append_log(app, msg);
    g_free(msg);
    launch_plot_viewer(app, run_dir, file->path);
  }

  if (changed == 0 && after->len > 0) {
    PlotFile *latest = latest_plot_file(after);
    if (latest) {
      gchar *msg = g_strdup_printf(
          "[GUI] No updated plot detected; opening most recent plot: %s\n",
          latest->path);
      append_log(app, msg);
      g_free(msg);
      launch_plot_viewer(app, run_dir, latest->path);
    }
  } else if (after->len == 0) {
    append_log(app, "[GUI] No plot files found in run directory.\n");
  }

  g_ptr_array_free(after, TRUE);
}

static gboolean run_plot_hook(App *app) {
  const gchar *cmd = gtk_entry_get_text(GTK_ENTRY(app->entry_plot_cmd));
  const gchar *run_dir = gtk_entry_get_text(GTK_ENTRY(app->entry_run_dir));
  if (!cmd || !*cmd) return TRUE;

  gchar *argv[] = {(gchar *)"/bin/bash", (gchar *)"-lc", (gchar *)cmd, NULL};
  gchar *out = NULL;
  gchar *err = NULL;
  gint exit_status = 0;
  GError *gerr = NULL;
  GPtrArray *before = collect_plot_files(run_dir);

  append_log(app, "[GUI] Running plot hook...\n");
  if (!g_spawn_sync(run_dir, argv, NULL, 0, NULL, NULL, &out, &err, &exit_status, &gerr)) {
    gchar *msg = g_strdup_printf("[GUI] Plot hook failed to start: %s\n", gerr ? gerr->message : "unknown");
    append_log(app, msg);
    g_free(msg);
    if (gerr) g_error_free(gerr);
    g_free(out);
    g_free(err);
    g_ptr_array_free(before, TRUE);
    return FALSE;
  }

  if (out && *out) append_log(app, out);
  if (err && *err) append_log(app, err);
  if (!WIFEXITED(exit_status) || WEXITSTATUS(exit_status) != 0) {
    append_log(app, "[GUI] Plot hook returned non-zero status.\n");
    g_free(out);
    g_free(err);
    g_ptr_array_free(before, TRUE);
    return FALSE;
  }
  append_log(app, "[GUI] Plot hook completed.\n");
  open_updated_plots(app, run_dir, before);
  g_ptr_array_free(before, TRUE);
  g_free(out);
  g_free(err);
  return TRUE;
}

static void on_choose_path(GtkButton *btn, gpointer user_data);

static void free_path_picker(gpointer data, GClosure *closure) {
  (void)closure;
  g_free(data);
}

static void attach_path_picker(GtkWidget *button, App *app, GtkWidget *entry,
                               gboolean select_folder) {
  PathPickerData *data = g_new0(PathPickerData, 1);
  data->entry = entry;
  data->window = app->window;
  data->select_folder = select_folder;
  g_signal_connect_data(button, "clicked", G_CALLBACK(on_choose_path), data,
                        free_path_picker, 0);
}

static void on_choose_path(GtkButton *btn, gpointer user_data) {
  PathPickerData *pp = (PathPickerData *)user_data;
  GtkFileChooserAction action = pp->select_folder ? GTK_FILE_CHOOSER_ACTION_SELECT_FOLDER : GTK_FILE_CHOOSER_ACTION_OPEN;
  const gchar *title = pp->select_folder ? "Select Directory" : "Select File";

  GtkWidget *dialog = gtk_file_chooser_dialog_new(
      title, GTK_WINDOW(pp->window), action, "_Cancel", GTK_RESPONSE_CANCEL, "_Select", GTK_RESPONSE_ACCEPT, NULL);
  if (gtk_dialog_run(GTK_DIALOG(dialog)) == GTK_RESPONSE_ACCEPT) {
    char *path = gtk_file_chooser_get_filename(GTK_FILE_CHOOSER(dialog));
    gtk_entry_set_text(GTK_ENTRY(pp->entry), path);
    g_free(path);
  }
  gtk_widget_destroy(dialog);
  (void)btn;
}

static gboolean on_io_ready(GIOChannel *source, GIOCondition condition, gpointer data) {
  App *app = (App *)data;
  if (condition & (G_IO_HUP | G_IO_ERR | G_IO_NVAL)) return FALSE;

  gchar buf[2048];
  gsize bytes_read = 0;
  GError *err = NULL;
  GIOStatus st = g_io_channel_read_chars(source, buf, sizeof(buf) - 1, &bytes_read, &err);
  if (st == G_IO_STATUS_ERROR) {
    append_log(app, "[GUI] Failed to read process output.\n");
    if (err) g_error_free(err);
    return FALSE;
  }
  if (bytes_read > 0) {
    buf[bytes_read] = '\0';
    append_log(app, buf);
  }
  return TRUE;
}

static void cleanup_process_io(App *app) {
  if (app->stdout_watch_id) g_source_remove(app->stdout_watch_id);
  if (app->stderr_watch_id) g_source_remove(app->stderr_watch_id);
  app->stdout_watch_id = 0;
  app->stderr_watch_id = 0;
  if (app->stdout_ch) g_io_channel_unref(app->stdout_ch);
  if (app->stderr_ch) g_io_channel_unref(app->stderr_ch);
  app->stdout_ch = NULL;
  app->stderr_ch = NULL;
}

static void on_child_exit(GPid pid, gint status, gpointer data) {
  App *app = (App *)data;
  cleanup_process_io(app);
  g_spawn_close_pid(pid);
  app->child_pid = 0;
  app->running = FALSE;
  gtk_widget_set_sensitive(app->btn_run, TRUE);
  gtk_widget_set_sensitive(app->btn_stop, FALSE);

  if (WIFEXITED(status)) {
    gchar *msg = g_strdup_printf("[GUI] Process exited with code %d.\n", WEXITSTATUS(status));
    append_log(app, msg);
    g_free(msg);
  } else if (WIFSIGNALED(status)) {
    gchar *msg = g_strdup_printf("[GUI] Process terminated by signal %d.\n", WTERMSIG(status));
    append_log(app, msg);
    g_free(msg);
  } else {
    append_log(app, "[GUI] Process finished.\n");
  }
  set_status(app, "Idle");
}

static void on_load_input(GtkButton *btn, gpointer data) {
  App *app = (App *)data;
  gchar *path = build_inputpar_path(app);
  gchar *content = NULL;
  gsize len = 0;
  GError *err = NULL;

  if (!g_file_get_contents(path, &content, &len, &err)) {
    gchar *msg = g_strdup_printf("Failed to read %s: %s", path, err ? err->message : "unknown error");
    set_status(app, msg);
    append_log(app, "[GUI] ");
    append_log(app, msg);
    append_log(app, "\n");
    g_free(msg);
    if (err) g_error_free(err);
    g_free(path);
    return;
  }

  set_text_to_view(app->text_input, content);
  sync_form_from_text(app);
  set_status(app, "Loaded inputpar.txt");
  append_log(app, "[GUI] Loaded input parameters.\n");
  g_free(content);
  g_free(path);
  (void)btn;
}

static void on_save_input(GtkButton *btn, gpointer data) {
  App *app = (App *)data;
  GError *err = NULL;
  if (save_inputpar(app, &err)) {
    set_status(app, "Saved inputpar.txt");
    append_log(app, "[GUI] Saved input parameters.\n");
  } else {
    gchar *msg = g_strdup_printf("Failed to save inputpar.txt: %s", err ? err->message : "unknown error");
    set_status(app, msg);
    append_log(app, "[GUI] ");
    append_log(app, msg);
    append_log(app, "\n");
    g_free(msg);
  }
  if (err) g_error_free(err);
  (void)btn;
}

static void on_text_to_form(GtkButton *btn, gpointer data) {
  App *app = (App *)data;
  sync_form_from_text(app);
  set_status(app, "Updated form from text");
  (void)btn;
}

static void on_form_to_text(GtkButton *btn, gpointer data) {
  App *app = (App *)data;
  sync_text_from_form(app);
  set_status(app, "Applied form values to text");
  (void)btn;
}

static void on_plot_clicked(GtkButton *btn, gpointer data) {
  App *app = (App *)data;
  if (run_plot_hook(app)) set_status(app, "Plot command finished");
  else set_status(app, "Plot command failed");
  (void)btn;
}

static void on_clear_log(GtkButton *btn, gpointer data) {
  App *app = (App *)data;
  GtkTextBuffer *buf = gtk_text_view_get_buffer(GTK_TEXT_VIEW(app->text_log));
  gtk_text_buffer_set_text(buf, "", -1);
  (void)btn;
}

static void on_stop_run(GtkButton *btn, gpointer data) {
  App *app = (App *)data;
  if (app->running && app->child_pid > 0) {
    kill(app->child_pid, SIGTERM);
    append_log(app, "[GUI] Sent SIGTERM to running process.\n");
    set_status(app, "Stopping...");
  }
  (void)btn;
}

static void on_start_run(GtkButton *btn, gpointer data) {
  App *app = (App *)data;
  if (app->running) return;

  const gchar *run_dir = gtk_entry_get_text(GTK_ENTRY(app->entry_run_dir));
  const gchar *bin = gtk_entry_get_text(GTK_ENTRY(app->entry_bin));
  int nproc = gtk_spin_button_get_value_as_int(GTK_SPIN_BUTTON(app->spin_nproc));
  GError *err = NULL;

  if (!g_file_test(run_dir, G_FILE_TEST_IS_DIR)) {
    set_status(app, "Run directory is invalid.");
    append_log(app, "[GUI] Invalid run directory.\n");
    return;
  }
  if (!g_file_test(bin, G_FILE_TEST_IS_REGULAR)) {
    set_status(app, "SMIwiz binary path is invalid.");
    append_log(app, "[GUI] Invalid SMIwiz binary.\n");
    return;
  }
  if (!save_inputpar(app, &err)) {
    gchar *msg = g_strdup_printf("Save failed before run: %s", err ? err->message : "unknown error");
    set_status(app, msg);
    append_log(app, "[GUI] ");
    append_log(app, msg);
    append_log(app, "\n");
    g_free(msg);
    if (err) g_error_free(err);
    return;
  }

  gchar *input_path = build_inputpar_path(app);
  gchar *cmd = g_strdup_printf("mpirun -n %d \"%s\" $(cat \"%s\")", nproc, bin, input_path);
  gchar *argv[] = {(gchar *)"/bin/bash", (gchar *)"-lc", cmd, NULL};
  gint out_fd = -1, err_fd = -1;

  append_log(app, "[GUI] Running: ");
  append_log(app, cmd);
  append_log(app, "\n");

  if (!g_spawn_async_with_pipes(run_dir, argv, NULL, G_SPAWN_DO_NOT_REAP_CHILD, NULL, NULL, &app->child_pid, NULL, &out_fd, &err_fd, &err)) {
    gchar *msg = g_strdup_printf("Failed to start process: %s", err ? err->message : "unknown error");
    set_status(app, msg);
    append_log(app, "[GUI] ");
    append_log(app, msg);
    append_log(app, "\n");
    g_free(msg);
    if (err) g_error_free(err);
    g_free(input_path);
    g_free(cmd);
    return;
  }

  app->stdout_ch = g_io_channel_unix_new(out_fd);
  app->stderr_ch = g_io_channel_unix_new(err_fd);
  g_io_channel_set_encoding(app->stdout_ch, NULL, NULL);
  g_io_channel_set_encoding(app->stderr_ch, NULL, NULL);
  g_io_channel_set_flags(app->stdout_ch, G_IO_FLAG_NONBLOCK, NULL);
  g_io_channel_set_flags(app->stderr_ch, G_IO_FLAG_NONBLOCK, NULL);
  app->stdout_watch_id = g_io_add_watch(app->stdout_ch, G_IO_IN | G_IO_HUP | G_IO_ERR, on_io_ready, app);
  app->stderr_watch_id = g_io_add_watch(app->stderr_ch, G_IO_IN | G_IO_HUP | G_IO_ERR, on_io_ready, app);
  g_child_watch_add(app->child_pid, on_child_exit, app);

  app->running = TRUE;
  gtk_widget_set_sensitive(app->btn_run, FALSE);
  gtk_widget_set_sensitive(app->btn_stop, TRUE);
  set_status(app, "Running");

  g_free(input_path);
  g_free(cmd);
  (void)btn;
}

static GtkWidget *create_card(const char *title, GtkWidget **content_out) {
  GtkWidget *card = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
  add_class(card, "card");

  if (title) {
    GtkWidget *title_label = gtk_label_new(title);
    gtk_label_set_xalign(GTK_LABEL(title_label), 0.0f);
    add_class(title_label, "card-title");
    gtk_box_pack_start(GTK_BOX(card), title_label, FALSE, FALSE, 0);
  }

  GtkWidget *content = gtk_box_new(GTK_ORIENTATION_VERTICAL, 6);
  gtk_box_pack_start(GTK_BOX(card), content, TRUE, TRUE, 0);
  if (content_out) *content_out = content;
  return card;
}

static GtkWidget *make_field_label(const char *label, const char *style_class) {
  GtkWidget *lbl = gtk_label_new(label);
  gtk_label_set_xalign(GTK_LABEL(lbl), 0.0f);
  gtk_widget_set_halign(lbl, GTK_ALIGN_START);
  if (style_class) add_class(lbl, style_class);
  return lbl;
}

static GtkWidget *make_path_row(GtkWidget *grid, int row, const char *label,
                                App *app, GtkWidget **entry_out, gboolean folder) {
  GtkWidget *lbl = make_field_label(label, "field-label");
  GtkWidget *entry = gtk_entry_new();
  GtkWidget *browse = gtk_button_new_with_label("Browse");
  add_class(browse, "small");
  gtk_widget_set_hexpand(entry, TRUE);
  gtk_grid_attach(GTK_GRID(grid), lbl, 0, row, 1, 1);
  gtk_grid_attach(GTK_GRID(grid), entry, 1, row, 1, 1);
  gtk_grid_attach(GTK_GRID(grid), browse, 2, row, 1, 1);
  *entry_out = entry;
  attach_path_picker(browse, app, entry, folder);
  return entry;
}

static void add_form_field(App *app, GtkWidget *grid, int idx, int slot, const char *key, const char *label) {
  int col_group = slot % 2;
  int row = slot / 2;
  int col = col_group * 2;
  GtkWidget *lbl = make_field_label(label, "field-label");
  GtkWidget *entry = gtk_entry_new();
  gtk_widget_set_hexpand(entry, TRUE);
  gtk_grid_attach(GTK_GRID(grid), lbl, col, row, 1, 1);
  gtk_grid_attach(GTK_GRID(grid), entry, col + 1, row, 1, 1);
  app->fields[idx].key = key;
  app->fields[idx].label = label;
  app->fields[idx].entry = entry;
}

static void add_form_tile(App *app, GtkWidget *grid, int idx, int row, int col,
                          const char *key, const char *label) {
  GtkWidget *tile = gtk_box_new(GTK_ORIENTATION_VERTICAL, 2);
  GtkWidget *lbl = make_field_label(label, "tile-label");
  GtkWidget *entry = gtk_entry_new();
  gtk_widget_set_hexpand(entry, TRUE);
  gtk_box_pack_start(GTK_BOX(tile), lbl, FALSE, FALSE, 0);
  gtk_box_pack_start(GTK_BOX(tile), entry, FALSE, FALSE, 0);
  gtk_grid_attach(GTK_GRID(grid), tile, col, row, 1, 1);
  app->fields[idx].key = key;
  app->fields[idx].label = label;
  app->fields[idx].entry = entry;
}

static GtkWidget *build_project_card(App *app) {
  GtkWidget *content = NULL;
  GtkWidget *card = create_card("Project & Runtime", &content);

  GtkWidget *path_grid = gtk_grid_new();
  gtk_grid_set_row_spacing(GTK_GRID(path_grid), 6);
  gtk_grid_set_column_spacing(GTK_GRID(path_grid), 8);
  make_path_row(path_grid, 0, "Project Directory", app, &app->entry_project, TRUE);
  make_path_row(path_grid, 1, "Run Directory", app, &app->entry_run_dir, TRUE);
  make_path_row(path_grid, 2, "SMIwiz Binary", app, &app->entry_bin, FALSE);
  gtk_box_pack_start(GTK_BOX(content), path_grid, FALSE, FALSE, 0);

  GtkWidget *sep = gtk_separator_new(GTK_ORIENTATION_HORIZONTAL);
  gtk_box_pack_start(GTK_BOX(content), sep, FALSE, FALSE, 0);

  GtkWidget *run_grid = gtk_grid_new();
  gtk_grid_set_row_spacing(GTK_GRID(run_grid), 6);
  gtk_grid_set_column_spacing(GTK_GRID(run_grid), 8);

  GtkWidget *lbl_np = make_field_label("MPI Ranks", "field-label");
  app->spin_nproc = gtk_spin_button_new_with_range(1, 1024, 1);
  gtk_spin_button_set_value(GTK_SPIN_BUTTON(app->spin_nproc), 2);
  gtk_widget_set_hexpand(app->spin_nproc, FALSE);

  GtkWidget *lbl_mode = make_field_label("Mode", "field-label");
  app->combo_mode = gtk_combo_box_text_new();
  gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(app->combo_mode), "0  Forward modeling");
  gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(app->combo_mode), "1  FWI");
  gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(app->combo_mode), "2  RTM");
  gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(app->combo_mode), "3  Data-domain LSRTM");
  gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(app->combo_mode), "4  FWI gradient");
  gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(app->combo_mode), "5  Source inversion");
  gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(app->combo_mode), "6  ADCIG");
  gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(app->combo_mode), "7  PSF Hessian");
  gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(app->combo_mode), "8  Migration deconvolution (PCG)");
  gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(app->combo_mode), "9  Migration deconvolution (FFT-Wiener)");
  gtk_combo_box_text_append_text(GTK_COMBO_BOX_TEXT(app->combo_mode), "10  Up-down wavefield separation");
  gtk_combo_box_set_active(GTK_COMBO_BOX(app->combo_mode), 0);
  gtk_widget_set_hexpand(app->combo_mode, TRUE);

  gtk_grid_attach(GTK_GRID(run_grid), lbl_np, 0, 0, 1, 1);
  gtk_grid_attach(GTK_GRID(run_grid), app->spin_nproc, 1, 0, 1, 1);
  gtk_grid_attach(GTK_GRID(run_grid), lbl_mode, 2, 0, 1, 1);
  gtk_grid_attach(GTK_GRID(run_grid), app->combo_mode, 3, 0, 1, 1);
  gtk_box_pack_start(GTK_BOX(content), run_grid, FALSE, FALSE, 0);

  GtkWidget *run_row = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
  app->btn_run = gtk_button_new_with_label("Run");
  app->btn_stop = gtk_button_new_with_label("Stop");
  add_class(app->btn_run, "primary");
  add_class(app->btn_stop, "danger");
  gtk_widget_set_sensitive(app->btn_stop, FALSE);
  gtk_box_pack_start(GTK_BOX(run_row), app->btn_run, TRUE, TRUE, 0);
  gtk_box_pack_start(GTK_BOX(run_row), app->btn_stop, TRUE, TRUE, 0);
  gtk_box_pack_start(GTK_BOX(content), run_row, FALSE, FALSE, 0);

  return card;
}

static GtkWidget *build_parameters_card(App *app) {
  GtkWidget *content = NULL;
  GtkWidget *card = create_card("Common Parameters", &content);

  GtkWidget *files_label = make_field_label("File Names", "section-label");
  gtk_box_pack_start(GTK_BOX(content), files_label, FALSE, FALSE, 0);

  GtkWidget *file_grid = gtk_grid_new();
  gtk_grid_set_row_spacing(GTK_GRID(file_grid), 6);
  gtk_grid_set_column_spacing(GTK_GRID(file_grid), 8);
  gtk_grid_set_column_homogeneous(GTK_GRID(file_grid), FALSE);
  add_form_field(app, file_grid, 0, 0, "acquifile", "acquifile");
  add_form_field(app, file_grid, 1, 1, "vpfile", "vpfile");
  add_form_field(app, file_grid, 2, 2, "rhofile", "rhofile");
  add_form_field(app, file_grid, 3, 3, "stffile", "stffile");
  gtk_box_pack_start(GTK_BOX(content), file_grid, FALSE, FALSE, 0);

  GtkWidget *other_label = make_field_label("Model, Time & Other Parameters", "section-label");
  gtk_box_pack_start(GTK_BOX(content), other_label, FALSE, FALSE, 0);

  GtkWidget *other_grid = gtk_grid_new();
  gtk_grid_set_row_spacing(GTK_GRID(other_grid), 6);
  gtk_grid_set_column_spacing(GTK_GRID(other_grid), 8);
  gtk_grid_set_column_homogeneous(GTK_GRID(other_grid), TRUE);
  add_form_tile(app, other_grid, 8, 0, 0, "n1", "n1");
  add_form_tile(app, other_grid, 9, 0, 1, "n2", "n2");
  add_form_tile(app, other_grid, 10, 0, 2, "n3", "n3");
  add_form_tile(app, other_grid, 14, 0, 3, "order", "order");
  add_form_tile(app, other_grid, 11, 1, 0, "d1", "d1");
  add_form_tile(app, other_grid, 12, 1, 1, "d2", "d2");
  add_form_tile(app, other_grid, 13, 1, 2, "d3", "d3");
  add_form_tile(app, other_grid, 4, 1, 3, "freesurf", "freesurf");
  add_form_tile(app, other_grid, 5, 2, 0, "nt", "nt");
  add_form_tile(app, other_grid, 6, 2, 1, "dt", "dt");
  add_form_tile(app, other_grid, 7, 2, 2, "nb", "nb");
  add_form_tile(app, other_grid, 15, 2, 3, "eachopt", "eachopt");
  gtk_box_pack_start(GTK_BOX(content), other_grid, FALSE, FALSE, 0);

  return card;
}

static GtkWidget *build_editor_card(App *app, GtkWidget **btn_load_out,
                                    GtkWidget **btn_save_out,
                                    GtkWidget **btn_text_to_form_out,
                                    GtkWidget **btn_form_to_text_out) {
  GtkWidget *card = gtk_box_new(GTK_ORIENTATION_VERTICAL, 6);
  add_class(card, "card");

  GtkWidget *head = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
  GtkWidget *title = make_field_label("inputpar.txt", "card-title");
  gtk_box_pack_start(GTK_BOX(head), title, FALSE, FALSE, 0);

  GtkWidget *btn_load = gtk_button_new_with_label("Load");
  GtkWidget *btn_save = gtk_button_new_with_label("Save");
  GtkWidget *btn_text_to_form = gtk_button_new_with_label("Text -> Form");
  GtkWidget *btn_form_to_text = gtk_button_new_with_label("Form -> Text");
  add_class(btn_load, "small");
  add_class(btn_save, "small");
  add_class(btn_text_to_form, "small");
  add_class(btn_form_to_text, "small");
  gtk_box_pack_end(GTK_BOX(head), btn_form_to_text, FALSE, FALSE, 0);
  gtk_box_pack_end(GTK_BOX(head), btn_text_to_form, FALSE, FALSE, 0);
  gtk_box_pack_end(GTK_BOX(head), btn_save, FALSE, FALSE, 0);
  gtk_box_pack_end(GTK_BOX(head), btn_load, FALSE, FALSE, 0);
  gtk_box_pack_start(GTK_BOX(card), head, FALSE, FALSE, 0);

  GtkWidget *sw_input = gtk_scrolled_window_new(NULL, NULL);
  gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(sw_input),
                                 GTK_POLICY_AUTOMATIC, GTK_POLICY_AUTOMATIC);
  gtk_widget_set_vexpand(sw_input, TRUE);
  gtk_scrolled_window_set_min_content_height(GTK_SCROLLED_WINDOW(sw_input), 120);
  add_class(sw_input, "editor-scroll");

  app->text_input = gtk_text_view_new();
  gtk_text_view_set_monospace(GTK_TEXT_VIEW(app->text_input), TRUE);
  gtk_text_view_set_left_margin(GTK_TEXT_VIEW(app->text_input), 8);
  gtk_text_view_set_right_margin(GTK_TEXT_VIEW(app->text_input), 8);
  gtk_text_view_set_top_margin(GTK_TEXT_VIEW(app->text_input), 6);
  gtk_text_view_set_bottom_margin(GTK_TEXT_VIEW(app->text_input), 6);
  gtk_container_add(GTK_CONTAINER(sw_input), app->text_input);
  gtk_box_pack_start(GTK_BOX(card), sw_input, TRUE, TRUE, 0);

  *btn_load_out = btn_load;
  *btn_save_out = btn_save;
  *btn_text_to_form_out = btn_text_to_form;
  *btn_form_to_text_out = btn_form_to_text;
  return card;
}

static GtkWidget *build_console_card(App *app, GtkWidget **btn_clear_out) {
  GtkWidget *card = gtk_box_new(GTK_ORIENTATION_VERTICAL, 8);
  add_class(card, "card");
  add_class(card, "console-card");

  GtkWidget *head = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 6);
  GtkWidget *title = make_field_label("Run Console", "card-title");
  GtkWidget *btn_clear = gtk_button_new_with_label("Clear");
  add_class(btn_clear, "ghost");
  gtk_box_pack_start(GTK_BOX(head), title, FALSE, FALSE, 0);
  gtk_box_pack_end(GTK_BOX(head), btn_clear, FALSE, FALSE, 0);
  gtk_box_pack_start(GTK_BOX(card), head, FALSE, FALSE, 0);

  GtkWidget *sw_log = gtk_scrolled_window_new(NULL, NULL);
  gtk_scrolled_window_set_policy(GTK_SCROLLED_WINDOW(sw_log),
                                 GTK_POLICY_AUTOMATIC, GTK_POLICY_AUTOMATIC);
  gtk_widget_set_vexpand(sw_log, TRUE);
  gtk_scrolled_window_set_min_content_height(GTK_SCROLLED_WINDOW(sw_log), 220);
  add_class(sw_log, "console-scroll");

  app->text_log = gtk_text_view_new();
  gtk_text_view_set_editable(GTK_TEXT_VIEW(app->text_log), FALSE);
  gtk_text_view_set_cursor_visible(GTK_TEXT_VIEW(app->text_log), FALSE);
  gtk_text_view_set_monospace(GTK_TEXT_VIEW(app->text_log), TRUE);
  gtk_text_view_set_left_margin(GTK_TEXT_VIEW(app->text_log), 8);
  gtk_text_view_set_right_margin(GTK_TEXT_VIEW(app->text_log), 8);
  gtk_text_view_set_top_margin(GTK_TEXT_VIEW(app->text_log), 6);
  gtk_text_view_set_bottom_margin(GTK_TEXT_VIEW(app->text_log), 6);
  add_class(app->text_log, "console-text");
  gtk_container_add(GTK_CONTAINER(sw_log), app->text_log);
  gtk_box_pack_start(GTK_BOX(card), sw_log, TRUE, TRUE, 0);

  *btn_clear_out = btn_clear;
  return card;
}

static GtkWidget *build_plot_card(App *app, GtkWidget **btn_plot_out) {
  GtkWidget *content = NULL;
  GtkWidget *card = create_card("Post-processing", &content);

  GtkWidget *row = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
  GtkWidget *lbl = make_field_label("Plot Command", "field-label");
  app->entry_plot_cmd = gtk_entry_new();
  gtk_entry_set_text(GTK_ENTRY(app->entry_plot_cmd), "bash plot.sh");
  gtk_widget_set_hexpand(app->entry_plot_cmd, TRUE);
  GtkWidget *btn_plot = gtk_button_new_with_label("Plot");
  add_class(btn_plot, "accent");
  gtk_box_pack_start(GTK_BOX(row), lbl, FALSE, FALSE, 0);
  gtk_box_pack_start(GTK_BOX(row), app->entry_plot_cmd, TRUE, TRUE, 0);
  gtk_box_pack_start(GTK_BOX(row), btn_plot, FALSE, FALSE, 0);
  gtk_box_pack_start(GTK_BOX(content), row, FALSE, FALSE, 0);

  *btn_plot_out = btn_plot;
  return card;
}

static void populate_default_paths(App *app) {
  gchar *cwd = g_get_current_dir();
  gchar *project = NULL;
  gchar *base = g_path_get_basename(cwd);
  if (g_strcmp0(base, "GUI") == 0) project = g_path_get_dirname(cwd);
  else project = g_strdup(cwd);

  gchar *bin = g_build_filename(project, "bin", "SMIwiz", NULL);
  gchar *run_dir = g_build_filename(project, "run_fwd", NULL);
  gtk_entry_set_text(GTK_ENTRY(app->entry_project), project);
  gtk_entry_set_text(GTK_ENTRY(app->entry_bin), bin);
  gtk_entry_set_text(GTK_ENTRY(app->entry_run_dir), run_dir);

  g_free(run_dir);
  g_free(bin);
  g_free(base);
  g_free(project);
  g_free(cwd);
}

static void build_ui(App *app) {
  GtkWidget *header = gtk_header_bar_new();
  gtk_header_bar_set_title(GTK_HEADER_BAR(header), "SMIwiz");
  gtk_header_bar_set_subtitle(GTK_HEADER_BAR(header),
                              "Seismic Modelling, Imaging & Inversion");
  gtk_header_bar_set_show_close_button(GTK_HEADER_BAR(header), TRUE);
  gtk_window_set_titlebar(GTK_WINDOW(app->window), header);

  GtkWidget *root = gtk_box_new(GTK_ORIENTATION_VERTICAL, 0);
  gtk_container_add(GTK_CONTAINER(app->window), root);

  GtkWidget *body = gtk_box_new(GTK_ORIENTATION_VERTICAL, 12);
  gtk_widget_set_margin_start(body, 14);
  gtk_widget_set_margin_end(body, 14);
  gtk_widget_set_margin_top(body, 12);
  gtk_widget_set_margin_bottom(body, 10);
  gtk_box_pack_start(GTK_BOX(root), body, TRUE, TRUE, 0);

  GtkWidget *main_paned = gtk_paned_new(GTK_ORIENTATION_HORIZONTAL);
  gtk_paned_set_wide_handle(GTK_PANED(main_paned), TRUE);
  gtk_box_pack_start(GTK_BOX(body), main_paned, TRUE, TRUE, 0);

  GtkWidget *left = gtk_box_new(GTK_ORIENTATION_VERTICAL, 10);
  GtkWidget *right = gtk_box_new(GTK_ORIENTATION_VERTICAL, 10);
  gtk_paned_pack1(GTK_PANED(main_paned), left, TRUE, FALSE);
  gtk_paned_pack2(GTK_PANED(main_paned), right, TRUE, FALSE);

  GtkWidget *btn_load = NULL;
  GtkWidget *btn_save = NULL;
  GtkWidget *btn_text_to_form = NULL;
  GtkWidget *btn_form_to_text = NULL;
  GtkWidget *btn_clear = NULL;
  GtkWidget *btn_plot = NULL;

  gtk_box_pack_start(GTK_BOX(left), build_project_card(app), FALSE, FALSE, 0);
  gtk_box_pack_start(GTK_BOX(left), build_parameters_card(app), FALSE, FALSE, 0);
  gtk_box_pack_start(GTK_BOX(left),
                     build_editor_card(app, &btn_load, &btn_save,
                                       &btn_text_to_form, &btn_form_to_text),
                     TRUE, TRUE, 0);

  gtk_box_pack_start(GTK_BOX(right), build_console_card(app, &btn_clear), TRUE, TRUE, 0);
  gtk_box_pack_start(GTK_BOX(right), build_plot_card(app, &btn_plot), FALSE, FALSE, 0);

  gtk_paned_set_position(GTK_PANED(main_paned), 720);

  GtkWidget *statusbar = gtk_box_new(GTK_ORIENTATION_HORIZONTAL, 8);
  add_class(statusbar, "statusbar");
  app->status_label = gtk_label_new("Idle");
  gtk_label_set_xalign(GTK_LABEL(app->status_label), 0.0f);
  add_class(app->status_label, "status-label");
  add_class(app->status_label, "status-idle");
  GtkWidget *hint = gtk_label_new("SMIwiz GTK Launcher");
  gtk_label_set_xalign(GTK_LABEL(hint), 1.0f);
  add_class(hint, "status-hint");
  gtk_box_pack_start(GTK_BOX(statusbar), app->status_label, FALSE, FALSE, 0);
  gtk_box_pack_end(GTK_BOX(statusbar), hint, FALSE, FALSE, 0);
  gtk_box_pack_end(GTK_BOX(root), statusbar, FALSE, FALSE, 0);

  g_signal_connect(btn_load, "clicked", G_CALLBACK(on_load_input), app);
  g_signal_connect(btn_save, "clicked", G_CALLBACK(on_save_input), app);
  g_signal_connect(btn_text_to_form, "clicked", G_CALLBACK(on_text_to_form), app);
  g_signal_connect(btn_form_to_text, "clicked", G_CALLBACK(on_form_to_text), app);
  g_signal_connect(btn_plot, "clicked", G_CALLBACK(on_plot_clicked), app);
  g_signal_connect(btn_clear, "clicked", G_CALLBACK(on_clear_log), app);
  g_signal_connect(app->btn_run, "clicked", G_CALLBACK(on_start_run), app);
  g_signal_connect(app->btn_stop, "clicked", G_CALLBACK(on_stop_run), app);

  populate_default_paths(app);
  on_load_input(GTK_BUTTON(btn_load), app);
}

int main(int argc, char **argv) {
  gtk_init(&argc, &argv);
  apply_theme();

  App app = {0};
  app.nfields = 16;

  app.window = gtk_window_new(GTK_WINDOW_TOPLEVEL);
  gtk_window_set_title(GTK_WINDOW(app.window), "SMIwiz GTK Launcher");
  gtk_window_set_default_size(GTK_WINDOW(app.window), 1400, 920);
  gtk_window_set_position(GTK_WINDOW(app.window), GTK_WIN_POS_CENTER);
  g_signal_connect(app.window, "destroy", G_CALLBACK(gtk_main_quit), NULL);

  build_ui(&app);

  gtk_widget_show_all(app.window);
  gtk_main();
  cleanup_process_io(&app);
  return 0;
}
