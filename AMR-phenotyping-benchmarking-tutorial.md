    def nested_cv(self): ### nested CV
        df_species,antibiotics=extract_infor(self.level,self.f_all,self.s,self.temp_path,self.software_name)
        for species, antibiotics in zip(df_species, antibiotics):

            ## antibiotics is the python list of benchmarked antibiotics for that species
            ## ID is the python list of PATRIC ID, e.g. [1352.10013,1352.10014, ..., 1354.10,1366.10]
            ## Y is the python list of phenotype for each sample in the same order as ID list
            antibiotics, ID, Y = load_data.extract_info(species, False, self.level)
            i_anti = 0
            for anti in antibiotics: ## evaluate each species-antibiotic dataset sequentially
                id_all = ID[i_anti]
                y_all = Y[i_anti]
                i_anti+=1

                '''                
                ! [Please specifiy the model's classifiers and feature matrix location here. ] 
                For example:
                CLASSIFIERS=['svm','lr', 'rf','lsvm']
                data_feature=pd.read_csv('<path_to_feature>', index_col=0,sep="\t")                                
                '''

                X_all = pd.concat([X_all, data_feature.reindex(X_all.index)], axis=1) ## load the feature matrix
                id_all = np.array(id_all)
                y_all = np.array(y_all)

                ## load in folds for nested CV
                p_names = name_utility.GETname_meta(species,anti,self.level)
                folds_txt=name_utility.GETname_folds(species,anti,self.level,self.f_kma,self.f_phylotree)
                folders_sample = json.load(open(folds_txt, "rb"))
                folders_index=name2index.Get_index(folders_sample,p_names) # CV folds
                for chosen_cl in CLASSIFIERS: # evaluate each classifier sequentially
                    _, _,save_name_score=name_utility.GETname_model(self.software_name, self.level,species, anti,chosen_cl,self.temp_path)
                    file_utility.make_dir(os.path.dirname(save_name_score))


                    ### metrics of 10 folds
                    mcc_test = []
                    f1_test = [] ## F1-macro
                    ## score_report could be used to extract metrics like precision-positive,
                    ## recall-positive, F1-positive, precision-negative, recall-negative, F1-negative, and accuracy
                    score_report_test = []
                    aucs_test = []

                    ### other outputs from nested CV
                    estimator_test=[] ##scikit-learn
                    hyperparameters_test = [] ## hyperparameters selected from inner loop CV for training in each of the 10 outer loop iteration
                    score_InnerLoop = []  ## the best metric scores of inner loops for each of the 10 outer loop iteration
                    index_InnerLoop=[] ## the order of the best hyperparameters in grid search
                    cv_results_InnerLoop=[] ## cv_results_ attributes of scikit-learn  sklearn.model_selection.GridSearchCV

                    ### testing results
                    sampleNames_test=[] ## sample PATRIC ID for a species-antibiotic combination/dataset
                    predictY_test=[] ## predicted AMR phenotype for each sample, ordered the same as sampleNames_test
                    true_Y=[] ## ground truth AMR phenotype for each sample, ordered the same as sampleNames_test



                    for out_cv in range(self.cv): ## outer loop of nested CV
                        print(species,anti,'. Starting outer: ', str(out_cv), '; chosen_cl: ', chosen_cl)

                        test_samples_index = folders_index[out_cv] ## a list of index of the test fold
                        id_test = id_all[test_samples_index]  ## sample name list of the test fold
                        y_test = y_all[test_samples_index] ## ground truth phenotype
                        train_val_index =folders_index[:out_cv] +folders_index[out_cv + 1:] ## 9 folds involved in inner loop for CV
                        id_val_train = id_all[list(itertools.chain.from_iterable(train_val_index))]  ## sample name list of the 9 folds
                        y_val_train = y_all[list(itertools.chain.from_iterable(train_val_index))] ## phenotype of the 9 folds
                        X_val_train=X_all.loc[id_val_train,:] ## feature matrix of samples from the 9 folds
                        X_test=X_all.loc[id_test,:] ##  feature matrix of samples of the test fold

                        '''
                        ! [Please specify the model's classifiers' hyperparameter selection range here. ] 
                        For example:
                        cl = RandomForestClassifier(random_state=1)
                        hyper_space hyper_space = [
                              {
                                "cl__n_estimators": [100, 200, 500, 1000],
                                "cl__criterion": ["entropy", "gini"],
                                "cl__max_features": ["auto"],
                                "cl__min_samples_split": [2,5,10],
                                "cl__min_samples_leaf": [1],
                                "cl__class_weight": ["balanced", None]
                              }
                            ]                         
                        '''
                        ###############################################################################################
                        ## typical procedures for nested CV inner loop hyperparameter selection.
                        ## note: this part can be vaired based on specific techniques, e.g. for Kover, this can be replaced with bound selection,
                        ## for neural networks model, this should be replaced with a hyperparameter optimization procedure accompanied by early stopping
                        ## (see function training in AMR_software/AytanAktug/nn/hyperpara.py)
                        ###############################################################################################
                        ### Grid search for hyperparameter selection
                        pipe = Pipeline(steps=[('cl', cl)])
                        search = GridSearchCV(estimator=pipe, param_grid=hyper_space, n_jobs=self.n_jobs,
                                                  scoring='f1_macro',
                                                  cv=create_generator(train_val_index), refit=True)


                        search.fit(X_all, y_all)
                        hyperparameters_test_sub=search.best_estimator_
                        scores_best=search.best_score_
                        index_best=search.best_index_
                        cv_results=search.cv_results_
                        current_pipe=hyperparameters_test_sub

                        # retrain on train and validation data using the optimal hyperparameters
                        current_pipe.fit(X_val_train, y_val_train)
                        y_test_pred = current_pipe.predict(X_test)
                        ###############################################################################################


                        # calculate metric scores
                        f1 = f1_score(y_test, y_test_pred, average='macro')
                        report = classification_report(y_test, y_test_pred, labels=[0, 1], output_dict=True)
                        mcc = matthews_corrcoef(y_test, y_test_pred)
                        fpr, tpr, _ = roc_curve(y_test, y_test_pred, pos_label=1)
                        roc_auc = auc(fpr, tpr)
                        f1_test.append(f1)
                        score_report_test.append(report)
                        aucs_test.append(roc_auc)
                        mcc_test.append(mcc)
                        hyperparameters_test.append(hyperparameters_test_sub)
                        score_InnerLoop.append(scores_best)
                        index_InnerLoop.append(index_best)
                        cv_results_InnerLoop.append(cv_results)
                        predictY_test.append( y_test_pred.tolist())
                        true_Y.append(y_test.tolist())
                        sampleNames_test.append(folders_sample[out_cv])
                        estimator_test.append(current_pipe)

                    ### Save metric scores and other model evaluation information
                    score ={'f1_test':f1_test,'score_report_test':score_report_test,'aucs_test':aucs_test,'mcc_test':mcc_test,
                         'predictY_test':predictY_test,'ture_Y':true_Y,'samples':sampleNames_test}
                    score2= {'hyperparameters_test':hyperparameters_test,'estimator_test':estimator_test,
                             'score_InnerLoop':score_InnerLoop,'index_InnerLoop':index_InnerLoop,'cv_results_InnerLoop':cv_results_InnerLoop}
                    with open(save_name_score + '_KMA_' + str(self.f_kma) + '_Tree_' + str(self.f_phylotree) + '.json',
                              'w') as f:  # overwrite mode
                        json.dump(score, f)
                    with open(save_name_score + '_kma_' + str(self.f_kma) + '_tree_' + str(self.f_phylotree) + '_model.pickle',
                              'wb') as f:  # overwrite mode
                        pickle.dump(score2, f)